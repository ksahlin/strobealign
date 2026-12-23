use std::cmp::min;
use std::collections::HashMap;
use std::fs::File;
use std::io::{BufReader, BufWriter, IsTerminal, Write};
use std::process::{ExitCode, exit};
use std::sync::mpsc::{Receiver, Sender, SyncSender, channel, sync_channel};
use std::sync::{Arc, Mutex};
use std::time::Instant;
use std::{env, io, thread, time};

use clap::Parser;
use clap::builder::Styles;
use clap::builder::styling::AnsiColor;
use fastrand::Rng;
use log::{debug, error, info, trace, warn};
use mimalloc::MiMalloc;
use strobealign::chain::{Chain, get_sorted_chains};
use strobealign::hit::HitsDetails;
use strobealign::indexer::make_index;
use strobealign::refseq::RefSequence;
use thiserror::Error;

use strobealign::aligner::{Aligner, Scores};
use strobealign::chainer::{Chainer, ChainingParameters, MAXIMUM_QUERY_LENGTH};
use strobealign::details::{ChainDetails, Details};
use strobealign::index::{IndexReadingError, StrobemerIndex, read_index};
use strobealign::insertsize::InsertSizeDistribution;
use strobealign::io::SequenceIOError;
use strobealign::io::fasta;
use strobealign::io::reads::{
    PeekableSequenceReader, interleaved_record_iterator, open_reads, record_iterator,
};
use strobealign::io::record::{RecordPair, SequenceRecord};
use strobealign::io::sam::{ReadGroup, SamHeader};
use strobealign::io::xopen::xopen;
use strobealign::mapq::MapqModel;
use strobealign::modes::abundance::{abundances_paired_end_read, abundances_single_end_read};
use strobealign::modes::align::{
    MappingParameters, SamOutput, align_paired_end_read, align_single_end_read,
};
use strobealign::modes::map::{map_paired_end_read, map_single_end_read};

use strobealign::mcsstrategy::McsStrategy;
use strobealign::seeding::{DEFAULT_AUX_LEN, InvalidSeedingParameter, SeedingParameters};
use strobealign::simdaligner::{InvalidScores, check_scores};

mod logger;

#[global_allocator]
static GLOBAL: MiMalloc = MiMalloc;

const VERSION: &str = env!("CARGO_PKG_VERSION");
const NAME: &str = env!("CARGO_PKG_NAME");
const RUSTFLAGS: Option<&str> = option_env!("RUSTFLAGS");
const STYLES: Styles = Styles::plain()
    .header(AnsiColor::Blue.on_default())
    .usage(AnsiColor::Blue.on_default())
    .placeholder(AnsiColor::Green.on_default());

#[derive(Parser, Debug)]
#[command(version, long_about = None, styles = STYLES, arg_required_else_help = true)]
#[rustfmt::skip]
struct Args {
    /// Number of threads
    #[arg(short, default_value_t = 1, value_name = "N")]
    threads: usize,

    /// Number of threads for indexing [default: same as -t]
    #[arg(long = "ithreads", hide = true)]
    indexing_threads: Option<usize>,

    /// Number of nucleotides processed by a worker thread at once
    #[arg(long, default_value_t = 1_000_000, hide = true)]
    chunk_size: usize,

    /// Write output to PATH instead of stdout
    #[arg(short = 'o', value_name = "PATH", help_heading = "Input/output")]
    output: Option<String>,

    /// Verbose output
    #[arg(short = 'v', help_heading = "Input/output")]
    verbose: bool,

    /// Highly verbose output
    #[arg(long = "trace", hide = true)]
    trace: bool,

    /// Do not show progress indicator [default: enable indicator if output is a terminal]
    #[arg(long = "no-progress", default_value_t = false, help_heading = "Input/output")]
    no_progress: bool,

    /// Only map reads, no base level alignment (produces PAF file)
    #[arg(short = 'x', help_heading = "Input/output")]
    map_only: bool,

    /// Exclude reference contigs that appear to be GRCh38 ALT contigs (uses a heuristic based on contig name)
    #[arg(long, help_heading = "Input/output")]
    exclude_alt: bool,

    /// Output the estimated abundance per contig (tabular output)
    #[arg(long, help_heading = "Input/output", conflicts_with = "map_only")]
    aemb: bool,

    /// Interleaved (or mixed single-end/paired-end) input
    #[arg(short = 'p', long, help_heading = "Input/output", conflicts_with = "reads_path2")]
    interleaved: bool,

    // args::ValueFlag<std::string> index_statistics(parser, "PATH", "Print statistics of indexing to PATH", {"index-statistics"});

    /// Generate the index and write it to disk.
    /// If read files are provided, they are used to estimate read length
    #[arg(short = 'i', long = "create-index", help_heading = "Input/output")]
    create_index: bool,

    /// Use an index previously generated with --create-index
    #[arg(long = "use-index", help_heading = "Input/output", conflicts_with = "create_index")]
    use_index: bool,

    // SAM output

    /// Emit =/X instead of M CIGAR operations
    #[arg(long, help_heading = "SAM output")]
    eqx: bool,

    /// Do not output the PG header line
    #[arg(long="no-PG", help_heading = "SAM output")]
    no_pg: bool,

    /// Do not output unmapped single-end reads. Do not output pairs where both reads are unmapped
    #[arg(short = 'U', help_heading = "SAM output")]
    only_mapped: bool,

    /// Read group ID
    #[arg(long, help_heading = "SAM output")]
    rg_id: Option<String>,

    /// Add read group metadata to SAM header (can be specified multiple times). Example: SM:samplename
    #[arg(long, help_heading = "SAM output")]
    rg: Vec<String>,

    /// Add extra details to SAM records (for debugging)
    #[arg(long, help_heading = "SAM output")]
    details: bool,

    /// Append FASTQ comment to SAM record
    #[arg(short = 'C', help_heading = "SAM output")]
    fastq_comments: bool,

    /// Retain at most N secondary alignments (is upper bounded by -M and depends on -S). Use -1 for no limit
    #[arg(
        short = 'N',
        default_value_t = 0,
        value_name = "N",
        allow_negative_numbers = true,
        help_heading = "SAM output"
    )]
    max_secondary: i64,

    /// Secondary threshold. Output only secondary alignments with score at least FRACTION of primary alignment score
    #[arg(
        long = "st",
        default_value_t = MappingParameters::default().secondary_threshold,
        value_name = "FRACTION",
        help_heading = "SAM output"
    )]
    secondary_threshold: f32,

    // Seeding arguments

    /// Mean read length [default: estimated from the first 500 records]
    #[arg(short, conflicts_with = "profile", help_heading = "Seeding")]
    read_length: Option<usize>,

    /// Read profile (cannot be used with -r). 'noisy' improves accuracy on error-prone reads but is slower
    #[arg(short = 'P', value_enum, help_heading = "Seeding")]
    profile: Option<CmdlineProfile>,

    /// Maximum seed length.
    /// For reasonable values on -l and -u, the seed length distribution is
    /// usually determined by parameters l and u. Then this parameter is only active in regions
    /// where syncmers are very sparse [default: read_length - 50]
    #[arg(short, help_heading = "Seeding", hide = true)]
    max_seed_length: Option<usize>,

    /// Syncmer (strobe) length (must be less than 32) [default: depends on read length]
    #[arg(short, help_heading = "Seeding")]
    k: Option<usize>,

    /// Submer size for creating syncmers. k - s must be even [default: k - 4]
    #[arg(short, help_heading = "Seeding")]
    s: Option<usize>,

    /// Start of downstream syncmer sampling window [default: depends on read length]
    #[arg(short, help_heading = "Seeding")]
    l: Option<usize>,

    /// End of downstream syncmer sampling window [default: depends on read length]
    #[arg(short, help_heading = "Seeding")]
    u: Option<usize>,

    /// Bitcount length between 2 and 63 [default: 8]
    #[arg(short, help_heading = "Seeding", hide = true)]
    c: Option<u32>,

    /// No. of top bits of hash to use as bucket indices (8-31) [default: inferred automatically]
    #[arg(short, help_heading = "Seeding")]
    bits: Option<u8>,

    /// No. of bits to use for secondary strobe hash
    #[arg(long, default_value_t = DEFAULT_AUX_LEN, value_name = "N", help_heading = "Seeding")]
    aux_len: u32,

    /// Multi-context seed strategy for finding hits
    #[arg(long = "mcs", value_enum, value_name = "STRATEGY", default_value_t = McsStrategy::default(), help_heading = "Search parameters")]
    mcs_strategy: McsStrategy,

    /// Top fraction of repetitive strobemers to filter out
    #[arg(short, default_value_t = 0.0002, help_heading = "Search parameters")]
    filter_fraction: f64,

    /// Try candidate sites with mapping score at least S of maximum mapping score
    #[arg(short = 'S', default_value_t = 0.5, help_heading = "Search parameters")]
    dropoff_threshold: f32,

    /// Maximum number of mapping sites to try
    #[arg(short = 'M', default_value_t = MappingParameters::default().max_tries, help_heading = "Search parameters")]
    max_tries: usize,

    /// Mapping quality model for single-end reads
    #[arg(long = "mapq-model", value_enum, value_name = "MODEL", default_value_t = MapqModel::default(), help_heading = "Search parameters")]
    mapq_model: MapqModel,

    /// Maximum allowed distance (in nucleotides) between filtered seeds.
    /// The lower the value, the more seeds are rescued.
    /// Use 0 to disable rescue
    #[arg(short = 'R', default_value_t = MappingParameters::default().rescue_distance, help_heading = "Search parameters")]
    rescue_distance: usize,

    // Collinear chaining parameters

    /// Search among up to N predecessor anchors
    #[arg(short = 'H', default_value_t = ChainingParameters::default().max_lookback, value_name = "N", help_heading = "Collinear chaining")]
    max_lookback: usize,

    /// Diagonal gap cost
    #[arg(long = "gd", default_value_t = ChainingParameters::default().diag_diff_penalty, help_heading = "Collinear chaining")]
    diag_diff_penalty: f32,

    /// Gap length cost
    #[arg(long = "gl", default_value_t = ChainingParameters::default().gap_length_penalty, help_heading = "Collinear chaining")]
    gap_length_penalty: f32,

    /// Best chain score threshold
    #[arg(long = "vp", default_value_t = ChainingParameters::default().valid_score_threshold, help_heading = "Collinear chaining")]
    valid_score_threshold: f32,

    /// Minimum score of chains below the --vp threshold kept for the supplementary search
    #[arg(long = "vs", default_value_t = ChainingParameters::default().min_chain_score, help_heading = "Collinear chaining")]
    min_chain_score: f32,

    /// Maximum allowed distance between anchors on the reference [default: same as read length]
    #[arg(long = "sg", help_heading = "Collinear chaining")]
    max_ref_gap: Option<usize>,

    /// Weight given to the number of anchors for the final score of chains
    #[arg(long = "mw", default_value_t = ChainingParameters::default().matches_weight, help_heading = "Collinear chaining")]
    matches_weight: f32,

    /// Maximum query/reference gap ratio between anchors
    #[arg(long = "mr", default_value_t = ChainingParameters::default().max_diagonal_ratio, help_heading = "Collinear chaining")]
    max_diagonal_ratio: f32,

    // Alignment parameters

    /// Match score
    #[arg(short = 'A', default_value_t = Scores::default().match_, value_name = "N", help_heading = "Alignment")]
    match_score: u8,

    /// Mismatch penalty
    #[arg(short = 'B', default_value_t = Scores::default().mismatch, value_name = "N", help_heading = "Alignment")]
    mismatch_score: u8,

    /// Gap open penalty
    #[arg(short = 'O', default_value_t = Scores::default().gap_open, value_name = "N", help_heading = "Alignment")]
    gap_open_penalty: u8,

    /// Gap extension penalty
    #[arg(short = 'E', default_value_t = Scores::default().gap_extend, value_name = "N", help_heading = "Alignment")]
    gap_extension_penalty: u8,

    /// Bonus added to the alignment score when no soft-clipping occurs
    #[arg(short = 'L', default_value_t = Scores::default().end_bonus, value_name = "N", help_heading = "Alignment")]
    end_bonus: u32,

    /// Use SSW extension instead of piecewise
    #[arg(long = "ssw", help_heading = "Alignment")]
    use_ssw: bool,

    /// Bandwidth of the piecewise start/end extensions, in diagonals
    #[arg(long = "bw", default_value_t = 1024, value_name = "N", help_heading = "Alignment")]
    bandwidth: usize,

    /// Maximal length of an extension alignment (before first and after last anchor). Use 0 for unlimited
    #[arg(long = "be", default_value_t = 10000, value_name = "N", help_heading = "Alignment")]
    max_extension: usize,

    /// Score dropoff of the piecewise start/end extensions, 0 to disable
    #[arg(long = "bd", default_value_t = 1036, value_name = "N", help_heading = "Alignment")]
    score_drop: u32,

    // Supplementary parameters

    /// Do not search for supplementary alignments
    #[arg(long = "no-supplementary", action = clap::ArgAction::SetFalse, help_heading = "Supplementary")]
    supplementary: bool,

    /// Minimum score for a supplementary alignment to be reported
    #[arg(long = "sm", default_value_t = MappingParameters::default().min_supplementary_score, value_name = "N", help_heading = "Supplementary")]
    min_supplementary_score: u32,

    /// Maximum gap between the primary and a supplementary, on the read or the reference
    #[arg(long = "ss", default_value_t = MappingParameters::default().max_supplementary_gap, value_name = "N", help_heading = "Supplementary")]
    max_supplementary_gap: usize,

    /// Fraction of the primary's read span a supplementary candidate may overlap
    #[arg(long = "so", default_value_t = MappingParameters::default().max_supplementary_overlap, value_name = "FRACTION", help_heading = "Supplementary")]
    max_supplementary_overlap: f32,

    /// Minimum insertion length that triggers tandem duplication detection (single-end only); 0 to disable
    #[arg(long = "dl", default_value_t = MappingParameters::default().min_duplication_length, value_name = "N", help_heading = "Duplications")]
    min_duplication_length: usize,

    /// Minimum fraction of the inserted bases a duplication must match to be reported
    #[arg(long = "dm", default_value_t = MappingParameters::default().min_duplication_matches, value_name = "FRACTION", help_heading = "Duplications")]
    min_duplication_matches: f32,

    /// Minimum length of the repeat unit in a multi-copy duplication
    #[arg(long = "du", default_value_t = MappingParameters::default().min_repeat_unit_length, value_name = "N", help_heading = "Duplications")]
    min_repeat_unit_length: usize,

    /// Bandwidth for re-aligning an insertion
    #[arg(long = "dw", default_value_t = MappingParameters::default().duplication_band, value_name = "N", help_heading = "Duplications")]
    duplication_band: usize,

    /// Skip the collapse of indel groups
    #[arg(long = "no-collapse", action = clap::ArgAction::SetFalse, hide = true)]
    collapse: bool,

    /// Path to input reference (in FASTA format)
    ref_path: String,

    /// Path to file with sequencing reads (in FASTQ or FASTA format)
    reads_path: Option<String>,

    /// Path to file with R2 reads if paired-end (in FASTQ or FASTA format)
    reads_path2: Option<String>,
}

#[derive(Debug, Clone, clap::ValueEnum)]
enum CmdlineProfile {
    Noisy,
}

#[derive(Debug, Error)]
enum CliError {
    #[error("{0}")]
    Io(#[from] io::Error),

    #[error("{0}")]
    SequenceIOError(#[from] SequenceIOError),

    #[error(transparent)]
    IndexReadingError(#[from] IndexReadingError),

    #[error(transparent)]
    InvalidSeedingParameter(#[from] InvalidSeedingParameter),

    #[error("No sequences found in the reference FASTA")]
    NoReference,

    #[error("Invalid scoring scheme: {0}")]
    InvalidScores(#[from] InvalidScores),

    #[error("When opening '{0}': {1}", .path, .e)]
    IoWithPath { e: io::Error, path: String },
}

fn main() -> ExitCode {
    match run() {
        Ok(()) => ExitCode::SUCCESS,
        Err(e) => {
            eprintln!("error: {}", e);

            ExitCode::FAILURE
        }
    }
}

fn run() -> Result<(), CliError> {
    sigpipe::reset();
    let args = Args::parse();
    let level = if args.trace {
        log::Level::Trace
    } else if args.verbose {
        log::Level::Debug
    } else {
        log::Level::Info
    };
    logger::init(level).unwrap();
    info!("This is {} {}", NAME, VERSION);
    let total_timer = Instant::now();

    let scores = Scores {
        match_: args.match_score,
        mismatch: args.mismatch_score,
        gap_open: args.gap_open_penalty,
        gap_extend: args.gap_extension_penalty,
        end_bonus: args.end_bonus,
    };
    // Only the piecewise path has a bound on the scheme, and --ssw does not take it.
    if !args.use_ssw {
        check_scores(scores)?;
    }

    if cfg!(target_os = "linux") {
        warn_clocksource();
    }
    debug!("RUSTFLAGS='{}'", RUSTFLAGS.unwrap_or(""));

    if !(0.0..=1.0).contains(&args.secondary_threshold) {
        error!(
            "Secondary threshold (--st) must be between 0 and 1, got {}",
            args.secondary_threshold
        );
        exit(2);
    }

    // Open R1 FASTQ file and estimate read length if necessary
    let read_length;
    let reads_reader1;

    if let Some(reads_path) = args.reads_path {
        let f1 = xopen(&reads_path).map_err(|e| CliError::IoWithPath {
            e,
            path: reads_path,
        })?;
        let mut reads_reader = PeekableSequenceReader::new(open_reads(f1));
        read_length = match args.read_length {
            Some(r) => r,
            None => {
                let r = estimate_read_length(&reads_reader.peek(500)?);
                info!("Estimated read length: {} bp", r);
                r
            }
        };
        reads_reader1 = Some(reads_reader);
    } else {
        if !args.create_index {
            error!("FASTQ path is required");
            exit(2);
        }
        if let Some(rl) = args.read_length {
            read_length = rl;
        } else {
            error!(
                "With --create-index, either provide a FASTQ path or specify the read length with -r"
            );
            exit(2);
        }
        reads_reader1 = None;
    }

    let mut parameters = if args.profile.is_some() {
        SeedingParameters::noisy()
    } else {
        SeedingParameters::new(read_length)
    }
    .with_k_s(args.k, args.s)?
    .with_window(args.l, args.u)?
    .with_aux_len(args.aux_len)?;
    if let Some(length) = args.max_seed_length {
        parameters = parameters.with_max_seed_length(length)?;
    }
    if let Some(bitcount) = args.c {
        parameters = parameters.with_bitcount(bitcount)?;
    }
    info!(
        "Read profile: {} {}",
        parameters.profile,
        if parameters.is_custom() {
            " (modified from default)"
        } else {
            ""
        }
    );

    debug!("  {:?}", parameters.syncmer);
    debug!("  {:?}", parameters.randstrobe);
    debug!(
        "  Maximum seed length: {}",
        parameters.randstrobe.max_dist as usize + parameters.syncmer.k
    );
    {
        let d = parameters.syncmer.k - parameters.syncmer.s + 1;
        debug!(
            "  Syncmers are on average sampled every k - s + 1 = {} nucleotides",
            d
        );
        debug!(
            "  Sampling window for second syncmer (in syncmers): [{}, {}]",
            parameters.randstrobe.w_min, parameters.randstrobe.w_max
        );
        debug!(
            "  Sampling window for second syncmer (in nucleotides): [{}, {}]",
            parameters.randstrobe.w_min * d,
            parameters.randstrobe.w_max * d
        );
    }

    // Read reference FASTA
    let ref_timer = Instant::now();
    let ref_file = xopen(&args.ref_path).map_err(|e| CliError::IoWithPath {
        e,
        path: args.ref_path.clone(),
    })?;
    let refseq = fasta::read_fasta_alt_aware(&mut BufReader::new(ref_file), args.exclude_alt)?;
    let time_reading_reference = ref_timer.elapsed().as_secs_f64();
    info!("Time reading reference: {:.2} s", time_reading_reference);
    let total_ref_size = refseq.total_length();
    let max_contig_size = refseq.max_contig_len().ok_or(CliError::NoReference)?;
    info!(
        "Reference size: {:.2} Mbp ({:.2} Mbp non-ACGTs; {} contig{}; largest: {:.2} Mbp{})",
        total_ref_size as f64 / 1E6,
        refseq.wildcards() as f64 / 1E6,
        refseq.names.len(),
        if refseq.names.len() != 1 { "s" } else { "" },
        max_contig_size as f64 / 1E6,
        if args.exclude_alt {
            format!(
                "; {:.2} Mbp ALT contigs excluded",
                refseq.alt_length() as f64 / 1E6
            )
            .to_string()
        } else {
            "".to_string()
        }
    );

    if !args.exclude_alt && is_possibly_grch38_with_alts(&refseq) {
        warn!(
            "\nWARNING: It appears that your reference is GRCh38 with ALT contigs. \
               It is highly recommended that you use --exclude-alt to avoid reduced mapping accuracy.\n"
        );
    }

    // Create the index
    debug!("Auxiliary hash length: {}", args.aux_len);
    info!("Multi-context seed strategy: {}", args.mcs_strategy);
    let bits = args
        .bits
        .unwrap_or_else(|| parameters.syncmer.pick_bits(&refseq));
    info!("Bits used to index buckets: {}", bits);

    let time_indexing;
    let index = if args.use_index {
        // Read the index from a file
        assert!(!args.create_index);
        let read_index_timer = Instant::now();
        let mut sti_path = args.ref_path.clone();
        sti_path.push_str(&parameters.filename_extension());
        info!("Reading index from {}", sti_path);
        let index = read_index(&sti_path, parameters.clone(), bits, refseq.starts.clone())?;
        time_indexing = read_index_timer.elapsed().as_secs_f64();
        info!("Time reading index: {:.2} s", time_indexing);

        index
    } else {
        let timer = Instant::now();
        let indexing_threads = args.indexing_threads.unwrap_or(args.threads);
        info!(
            "Indexing the reference using {} thread{} ...",
            indexing_threads,
            if indexing_threads == 1 { "" } else { "s" }
        );
        let (index, index_stats) = make_index(
            &refseq,
            parameters.clone(),
            bits,
            args.filter_fraction,
            indexing_threads,
        );
        time_indexing = timer.elapsed().as_secs_f64();
        info!("Time indexing: {:.2} s", time_indexing);
        debug!("{}", index_stats);

        index
    };
    debug!("Filtered cutoff count: {}", index.filter_cutoff());

    if args.create_index {
        let timer = Instant::now();
        let sti_path = args.ref_path + &parameters.filename_extension();
        info!("Writing index to {}", sti_path);
        index.write(sti_path)?;
        info!(
            "Total time writing index: {:.2} s",
            timer.elapsed().as_secs_f32()
        );

        exit(0);
    }

    let timer = Instant::now();
    let mapping_parameters = MappingParameters {
        // Negative -N argument disables limit
        max_secondary: if args.max_secondary < 0 {
            usize::MAX
        } else {
            args.max_secondary as usize
        },
        secondary_threshold: args.secondary_threshold,
        max_supplementary_gap: args.max_supplementary_gap,
        min_supplementary_score: args.min_supplementary_score,
        max_supplementary_overlap: args.max_supplementary_overlap,
        supplementary: args.supplementary,
        max_tries: args.max_tries,
        dropoff_threshold: args.dropoff_threshold,
        rescue_distance: args.rescue_distance,
        output_unmapped: !args.only_mapped,
        mcs_strategy: args.mcs_strategy,
        use_ssw: args.use_ssw,
        min_duplication_length: args.min_duplication_length,
        min_duplication_matches: args.min_duplication_matches,
        min_repeat_unit_length: args.min_repeat_unit_length,
        duplication_band: args.duplication_band,
        collapse: args.collapse,
        mapq_model: args.mapq_model,
    };

    let chaining_parameters = ChainingParameters {
        max_lookback: args.max_lookback,
        diag_diff_penalty: args.diag_diff_penalty,
        gap_length_penalty: args.gap_length_penalty,
        valid_score_threshold: args.valid_score_threshold,
        min_chain_score: args.min_chain_score,
        max_ref_gap: args.max_ref_gap,
        matches_weight: args.matches_weight,
        max_diagonal_ratio: args.max_diagonal_ratio,
    };
    debug!("{:?}", mapping_parameters);
    debug!("{:?}", chaining_parameters);
    debug!("{:?}", scores);

    let chainer = Chainer::new(index.k(), chaining_parameters);
    let aligner = if args.use_ssw {
        Aligner::new_ssw_only(scores)
    } else {
        Aligner::new(
            scores,
            index.k(),
            args.bandwidth,
            args.max_extension,
            args.score_drop,
        )
    };

    let cmd_line = env::args().skip(1).collect::<Vec<_>>().join(" ");
    let rg_id = match args.rg_id {
        Some(rg_id) => Some(rg_id),
        None if !args.rg.is_empty() => Some("1".to_string()),
        None => None,
    };
    let sam_output = SamOutput::new(args.details, args.eqx, rg_id.clone(), args.fastq_comments);
    let read_group = rg_id.map(|s| ReadGroup::new(&s, args.rg));

    let header = SamHeader::new(
        &refseq,
        if args.no_pg { None } else { Some(&cmd_line) },
        VERSION,
        read_group,
    );

    let out: Box<dyn Write + Send> = match args.output {
        Some(output) => Box::new(File::create(output)?),
        None => Box::new(io::stdout()),
    };
    let mut out = BufWriter::new(out);

    let mode = if args.map_only {
        Mode::Paf
    } else if args.aemb {
        Mode::Abundances
    } else {
        Mode::Sam
    };
    if mode == Mode::Sam {
        write!(out, "{}", header)?;
    }

    let reads_reader1 = reads_reader1.unwrap();
    let mut record_iter = if args.interleaved {
        interleaved_record_iterator(reads_reader1)
    } else {
        record_iterator(reads_reader1, args.reads_path2.as_deref()).map_err(|e| {
            CliError::IoWithPath {
                e,
                path: args.reads_path2.unwrap(),
            }
        })?
    };

    let chunks_iter = std::iter::from_fn(move || {
        let mut nucleotides = 0;
        let mut chunk = vec![];
        for record in record_iter.by_ref() {
            // A read error ends the work, dropping the unfinished chunk
            let record = match record {
                Ok(record) => record,
                Err(error) => return Some(Err(error)),
            };
            let r1_len = record.0.len();
            let r2_len = record.1.as_ref().map_or(0, |r2| r2.len());
            assert!(r1_len <= MAXIMUM_QUERY_LENGTH, "Read too long");
            assert!(r2_len <= MAXIMUM_QUERY_LENGTH, "Read too long");
            nucleotides += r1_len + r2_len;
            chunk.push(record);
            if nucleotides > args.chunk_size {
                break;
            }
        }

        if chunk.is_empty() {
            None
        } else {
            Some(Ok(chunk))
        }
    });

    let mapper = Mapper {
        index: &index,
        refseq: &refseq,
        mapping_parameters: &mapping_parameters,
        seeding_parameters: &parameters,
        chainer: &chainer,
        sam_output: &sam_output,
        aligner,
        include_unmapped: !args.only_mapped,
        mode,
        abundances: vec![0f64; refseq.names.len()],
    };

    let mode_message = match mode {
        Mode::Sam => "",
        Mode::Paf => " in mapping-only mode",
        Mode::Abundances => " in abundance estimation mode",
    };

    // When tracing, use just one thread to avoid interleaved output
    let n_threads = if args.trace { 1 } else { args.threads };
    info!(
        "Processing reads{} using {} thread{}",
        mode_message,
        n_threads,
        if n_threads != 1 { "s" } else { "" }
    );

    let show_progress = !args.no_progress && io::stderr().is_terminal();
    // TODO channel size?
    let (chunks_tx, chunks_rx) = sync_channel(n_threads);
    let reader_thread = thread::spawn(move || -> Result<(), SequenceIOError> {
        for (index, chunk) in chunks_iter.enumerate() {
            chunks_tx.send((index, chunk?)).unwrap();
        }
        drop(chunks_tx);

        Ok(())
    });
    let chunks_rx = Arc::new(Mutex::new(chunks_rx));

    #[allow(clippy::type_complexity)]
    let (out_tx, out_rx): (
        SyncSender<(usize, (Vec<u8>, Details))>,
        Receiver<(usize, (Vec<u8>, Details))>,
    ) = sync_channel(n_threads);
    let (progress_tx, progress_rx): (Sender<usize>, Receiver<_>) = channel();
    let (details_tx, details_rx): (Sender<Details>, Receiver<Details>) = channel();
    let out_arc = Arc::new(Mutex::new(out));
    let writer_thread = thread::spawn(move || {
        let mut map = HashMap::new();
        let mut next_index = 0;
        let mut total_details = Details::default();
        for (index, msg) in out_rx {
            map.insert(index, msg);
            while let Some((data, details)) = map.remove(&next_index) {
                out_arc.lock().unwrap().write_all(data.as_ref()).unwrap();
                total_details += details;
                if show_progress {
                    progress_tx.send(total_details.chain.n_reads).unwrap();
                }
                next_index += 1;
            }
        }
        details_tx.send(total_details).unwrap();
        drop(progress_tx);

        out_arc
    });

    let (abundances_tx, abundances_rx) = channel();

    let progress_thread = if show_progress {
        let thread = thread::spawn(move || {
            let timer = Instant::now();
            let mut time_to_wait = time::Duration::from_millis(10);
            let mut reported_time = Instant::now();
            let mut total_reads = 0;
            for n_reads in progress_rx {
                total_reads = n_reads;
                // Start with a small waiting time between updates so that there’s no delay if
                // there are very few reads to align.
                time_to_wait = min(time_to_wait * 2, time::Duration::from_millis(1000));
                let elapsed = timer.elapsed();
                if Instant::now() >= reported_time + time_to_wait {
                    eprint!(
                        " Mapped {:12.3} M reads @ {:8.2} us/read                   \r",
                        n_reads as f64 / 1E6,
                        elapsed.as_secs_f64() * 1E6 / n_reads as f64
                    );
                    reported_time = Instant::now();
                }
            }
            eprintln!(
                " Mapped {:12.3} M reads @ {:8.2} us/read                   \r",
                total_reads as f64 / 1E6,
                timer.elapsed().as_secs_f64() * 1E6 / total_reads as f64
            );
            eprintln!("Done!");
        });

        Some(thread)
    } else {
        None
    };

    // worker threads
    thread::scope(|s| {
        for _ in 0..n_threads {
            let mut mapper = mapper.clone();
            let out_tx = out_tx.clone();
            let chunks_rx = chunks_rx.clone();
            let abundances_tx = abundances_tx.clone();
            s.spawn(move || {
                loop {
                    let msg = chunks_rx.lock().unwrap().recv();
                    if let Ok((index, chunk)) = msg {
                        let mapped_chunk = mapper.map_chunk(chunk).unwrap();
                        out_tx.send((index, mapped_chunk)).unwrap();
                    } else {
                        break;
                    }
                }
                drop(chunks_rx);
                drop(out_tx);
                if mode == Mode::Abundances {
                    abundances_tx.send(mapper.abundances).unwrap();
                }
            });
        }
    });
    drop(out_tx);
    let read_chunks = reader_thread.join().unwrap();
    let details = details_rx.recv().unwrap();
    let out = writer_thread.join().unwrap();
    if let Some(thread) = progress_thread {
        thread.join().unwrap();
    }

    // If the reader thread encountered an IO error, it's reported here after the other threads finished up their work.
    read_chunks?;

    let mut out = Arc::into_inner(out).unwrap().into_inner().unwrap();

    if mode == Mode::Abundances {
        let mut abundances = vec![0f64; refseq.names.len()];
        for _ in 0..n_threads {
            let worker_abundances = abundances_rx.recv().unwrap();
            for i in 0..abundances.len() {
                abundances[i] += worker_abundances[i];
            }
        }
        output_abundances(&abundances, &refseq, &mut out)?;
    }

    print_statistics(
        &details,
        time_reading_reference,
        time_indexing,
        timer.elapsed().as_secs_f64(),
        total_timer.elapsed().as_secs_f64(),
    );

    Ok(())
}

fn print_statistics(
    details: &Details,
    reference_reading_time: f64,
    indexing_time: f64,
    mapping_time: f64,
    total_time: f64,
) {
    info!("");
    info!("# Statistics");
    info!("");
    info!(
        "Reads:                                    {:12}",
        details.chain.n_reads
    );
    debug!("");
    debug!("## Randstrobe lookup (without rescue)");
    debug!("");
    debug!(
        "Randstrobes                               {:12}     100.0 %   Per read: {:7.1}",
        details.chain.n_randstrobes,
        details.chain.n_randstrobes as f64 / details.chain.n_reads as f64
    );
    debug!(
        "  Full randstrobe found                   {:12} {:9.1} %",
        details.hits.full_found,
        100f64 * details.hits.full_found as f64 / details.chain.n_randstrobes as f64
    );
    debug!(
        "  Full randstrobe found but filtered      {:12} {:9.1} %",
        details.hits.full_filtered,
        100f64 * details.hits.full_filtered as f64 / details.chain.n_randstrobes as f64
    );
    debug!(
        "  Full randstrobe not found               {:12} {:9.1} %",
        details.hits.full_not_found,
        100f64 * details.hits.full_not_found as f64 / details.chain.n_randstrobes as f64
    );
    debug!(
        "    Partial randstrobe found              {:12} {:9.1} %",
        details.hits.partial_found,
        100f64 * details.hits.partial_found as f64 / details.chain.n_randstrobes as f64
    );
    debug!(
        "    Partial randstrobe found but filtered {:12} {:9.1} %",
        details.hits.partial_filtered,
        100f64 * details.hits.partial_filtered as f64 / details.chain.n_randstrobes as f64
    );
    debug!(
        "    Partial randstrobe not found          {:12} {:9.1} %",
        details.hits.partial_not_found,
        100f64 * details.hits.partial_not_found as f64 / details.chain.n_randstrobes as f64
    );
    debug!("");
    debug!(
        "Filtered but rescued randstrobes          {:12}",
        details.hits.rescued
    );
    debug!("");
    debug!("## Chaining");
    debug!("");
    debug!(
        "Found anchors:                            {:12}               Per read: {:7.1}",
        details.chain.n_anchors,
        details.chain.n_anchors as f64 / details.chain.n_reads as f64
    );
    debug!(
        "Found chains:                             {:12}               Per read: {:7.1}",
        details.chain.n_chains,
        details.chain.n_chains as f64 / details.chain.n_reads as f64
    );
    debug!("");
    debug!("## Alignments");
    debug!("");
    debug!(
        "Number of computed alignments:            {:12}               Per read: {:7.1}",
        details.align.tried_alignment,
        details.align.tried_alignment as f64 / details.chain.n_reads as f64
    );
    debug!(
        "Anchors used in piecewise alignments:     {:12}               Per read: {:7.1}",
        details.align.anchors,
        details.align.anchors as f64 / details.chain.n_reads as f64
    );
    debug!(
        "Anchors discarded due to hash collisions: {:12}",
        details.align.collisions
    );
    debug!(
        "Mates rescued by alignment:               {:12}",
        details.align.mate_rescue
    );
    debug!(
        "Indel groups collapsed:                   {:12}",
        details.align.collapsed_indel_groups
    );
    debug!(
        "Insertions re-aligned for duplications:   {:12}",
        details.align.duplication_candidates
    );
    debug!(
        "Insertions reinterpreted as duplications: {:12}",
        details.align.duplications
    );
    debug!(
        "Duplications with more than two copies:   {:12}",
        details.align.multi_copy_duplications
    );
    debug!(
        "Total extra copies in duplications:       {:12}",
        details.align.duplication_copies
    );
    debug!(
        "Supplementary candidates:                 {:12}               Per read: {:7.1}",
        details.align.supplementary_candidates,
        details.align.supplementary_candidates as f64 / details.chain.n_reads as f64
    );
    debug!(
        "Supplementary candidates extended:        {:12}               Per read: {:7.1}",
        details.align.supplementary_extended,
        details.align.supplementary_extended as f64 / details.chain.n_reads as f64
    );
    debug!(
        "Supplementary alignments reported:        {:12}               Per read: {:7.1}",
        details.align.supplementary,
        details.align.supplementary as f64 / details.chain.n_reads as f64
    );

    debug!("");
    debug!("## Mapping runtime breakdown");
    debug!("");
    // This is neither wall-clock time nor CPU time.
    debug!("(Summed per-thread wall-clock times.)");

    let total = details.chain.time_randstrobes
        + details.chain.time_find_hits
        + details.chain.time_sort_anchors
        + details.chain.time_chaining
        + details.chain.time_sort_chains
        + details.align.time_extend;
    debug!("");
    debug!(
        "Creating strobemers:         {:8.2} s  {:5.1} %",
        details.chain.time_randstrobes,
        details.chain.time_randstrobes * 100. / total
    );
    debug!(
        "Finding hits:                {:8.2} s  {:5.1} %",
        details.chain.time_find_hits,
        details.chain.time_find_hits * 100. / total
    );
    debug!(
        "Sorting anchors:             {:8.2} s  {:5.1} %",
        details.chain.time_sort_anchors,
        details.chain.time_sort_anchors * 100. / total
    );
    debug!(
        "Chaining (non-rescue mode):  {:8.2} s  {:5.1} %",
        details.chain.time_chaining,
        details.chain.time_chaining * 100. / total
    );
    debug!(
        "Sorting chains by score:     {:8.2} s  {:5.1} %",
        details.chain.time_sort_chains,
        details.chain.time_sort_chains * 100. / total
    );
    debug!(
        "Extending and pairing seeds: {:8.2} s  {:5.1} %",
        details.align.time_extend,
        details.align.time_extend * 100. / total
    );
    debug!(
        "  primary extension:         {:8.2} s  {:5.1} %",
        details.align.time_extend_primary,
        details.align.time_extend_primary * 100. / total
    );
    debug!(
        "  supplementary extension:   {:8.2} s  {:5.1} %",
        details.align.time_extend_supplementary,
        details.align.time_extend_supplementary * 100. / total
    );
    debug!(
        "Total:                       {:8.2} s  {:5.1} %",
        total, 100.
    );

    info!("");
    info!("## Runtimes");
    info!("");
    info!(
        "Reading reference:              {:8.2} s",
        reference_reading_time
    );
    info!("Reading or creating index:      {:8.2} s", indexing_time);
    info!("Mapping:                        {:8.2} s", mapping_time);
    info!("Total:                          {:8.2} s", total_time);
}

fn is_possibly_grch38_with_alts(refseq: &RefSequence) -> bool {
    refseq.total_length() == 3217346917 && refseq.names.len() == 3366
}

#[derive(PartialEq, Debug, Clone, Copy)]
enum Mode {
    Sam,
    Paf,
    Abundances,
}

#[derive(Clone)]
struct Mapper<'a> {
    index: &'a StrobemerIndex,
    refseq: &'a RefSequence,
    mapping_parameters: &'a MappingParameters,
    seeding_parameters: &'a SeedingParameters,
    sam_output: &'a SamOutput,
    aligner: Aligner,
    chainer: &'a Chainer,
    include_unmapped: bool,
    mode: Mode,
    abundances: Vec<f64>,
}

impl Mapper<'_> {
    fn map_chunk(
        &mut self, // TODO only because of abundances
        chunk: Vec<RecordPair>,
    ) -> Result<(Vec<u8>, Details), CliError> {
        let mut out = vec![];
        let mut rng = Rng::with_seed(0);
        let mut isizedist = InsertSizeDistribution::new();
        let mut cumulative_details = Details::default();
        for (r1, r2) in chunk {
            trace!("\nQuery: {}\nlength={}", r1.name, r1.len());

            // Only single-end alignment searches for supplementary alignments
            let supplementary = self.mapping_parameters.supplementary
                && r2.is_none()
                && matches!(self.mode, Mode::Sam);
            let (mut chains1, chain_details1, hits_details1) = get_sorted_chains(
                &r1.sequence,
                self.index,
                self.chainer,
                self.mapping_parameters.rescue_distance,
                self.mapping_parameters.mcs_strategy,
                supplementary,
                &mut rng,
            );

            if let Some(r2) = r2 {
                // paired-end
                let (chains2, chain_details2, hits_details2) = get_sorted_chains(
                    &r2.sequence,
                    self.index,
                    self.chainer,
                    self.mapping_parameters.rescue_distance,
                    self.mapping_parameters.mcs_strategy,
                    false,
                    &mut rng,
                );
                let mut chains_pair = [chains1, chains2];
                match self.mode {
                    Mode::Sam => {
                        cumulative_details += self.handle_sam_paired(
                            &mut out,
                            &r1,
                            &r2,
                            [hits_details1, hits_details2],
                            [chain_details1, chain_details2],
                            &mut chains_pair,
                            &mut isizedist,
                            &mut rng,
                        )?;
                    }
                    Mode::Paf => {
                        cumulative_details.hits += hits_details1;
                        cumulative_details.hits += hits_details2;
                        cumulative_details.chain += chain_details1;
                        cumulative_details.chain += chain_details2;
                        self.handle_paf_paired(
                            &mut out,
                            &r1,
                            &r2,
                            &mut isizedist,
                            &mut chains_pair,
                        )?;
                    }
                    Mode::Abundances => {
                        cumulative_details.hits += hits_details1;
                        cumulative_details.hits += hits_details2;
                        cumulative_details.chain += chain_details1;
                        cumulative_details.chain += chain_details2;
                        abundances_paired_end_read(
                            &r1,
                            &r2,
                            self.refseq,
                            &mut self.abundances,
                            &mut isizedist,
                            &mut chains_pair,
                        );
                    }
                }
            } else {
                // single-end
                match self.mode {
                    Mode::Sam => {
                        cumulative_details += self.handle_sam_single(
                            &mut out,
                            &r1,
                            hits_details1,
                            chain_details1,
                            &mut chains1,
                            &mut rng,
                        )?;
                    }
                    Mode::Paf => {
                        cumulative_details.hits += hits_details1;
                        cumulative_details.chain += chain_details1;
                        self.handle_paf_single(&mut out, &r1, &mut chains1)?;
                    }
                    Mode::Abundances => {
                        cumulative_details.hits += hits_details1;
                        cumulative_details.chain += chain_details1;
                        abundances_single_end_read(
                            &r1,
                            self.refseq,
                            &mut self.abundances,
                            &chains1,
                        );
                    }
                }
            }
        }
        Ok((out, cumulative_details))
    }

    fn handle_sam_paired(
        &self,
        out: &mut Vec<u8>,
        r1: &SequenceRecord,
        r2: &SequenceRecord,
        hits_details: [HitsDetails; 2],
        chain_details: [ChainDetails; 2],
        chains_pair: &mut [Vec<Chain>; 2],
        isizedist: &mut InsertSizeDistribution,
        rng: &mut Rng,
    ) -> Result<Details, std::io::Error> {
        let (mut sam_records, details) = align_paired_end_read(
            r1,
            r2,
            self.refseq,
            self.mapping_parameters,
            self.sam_output,
            self.seeding_parameters,
            isizedist,
            hits_details,
            chain_details,
            chains_pair,
            &self.aligner,
            rng,
        );
        if !self.include_unmapped && !sam_records[0].is_mapped() && !sam_records[1].is_mapped() {
            sam_records = vec![];
        }

        for sam_record in sam_records {
            writeln!(out, "{}", sam_record)?;
        }

        Ok(details)
    }

    fn handle_paf_paired(
        &self,
        out: &mut Vec<u8>,
        r1: &SequenceRecord,
        r2: &SequenceRecord,
        isizedist: &mut InsertSizeDistribution,
        chains_pair: &mut [Vec<Chain>; 2],
    ) -> std::io::Result<()> {
        let paf_records = map_paired_end_read(r1, r2, self.refseq, isizedist, chains_pair);
        for paf_record in paf_records {
            writeln!(out, "{}", paf_record)?;
        }

        Ok(())
    }

    fn handle_sam_single(
        &self,
        out: &mut Vec<u8>,
        r1: &SequenceRecord,
        hits_details: HitsDetails,
        chain_details: ChainDetails,
        chains: &mut [Chain],
        rng: &mut Rng,
    ) -> Result<Details, std::io::Error> {
        let (mut records, details) = align_single_end_read(
            r1,
            self.index,
            self.refseq,
            self.mapping_parameters,
            self.sam_output,
            hits_details,
            chain_details,
            chains,
            &self.aligner,
            rng,
        );
        if !self.include_unmapped && !records[0].is_mapped() {
            records = vec![];
        }

        for record in records {
            writeln!(out, "{}", record)?;
        }

        Ok(details)
    }

    fn handle_paf_single(
        &self,
        out: &mut Vec<u8>,
        r1: &SequenceRecord,
        chains: &mut [Chain],
    ) -> Result<(), std::io::Error> {
        let paf_records = map_single_end_read(r1, self.refseq, chains);
        for paf_record in paf_records {
            writeln!(out, "{}", paf_record)?;
        }

        Ok(())
    }
}

pub fn output_abundances<T: Write>(
    abundances: &[f64],
    refseq: &RefSequence,
    out: &mut T,
) -> io::Result<()> {
    #[allow(clippy::needless_range_loop)]
    for i in 0..refseq.names.len() {
        let normalized = abundances[i] / refseq.contig(i).len() as f64;
        writeln!(out, "{}\t{:.6}", refseq.names[i], normalized)?;
    }
    Ok(())
}

fn estimate_read_length(records: &[SequenceRecord]) -> usize {
    let mut s = 0;
    let mut n = 0;
    for record in records {
        s += record.sequence.len();
        n += 1;
    }

    s.checked_div(n).unwrap_or(0)
}

fn warn_clocksource() {
    if let Ok(result) =
        std::fs::read("/sys/devices/system/clocksource/clocksource0/current_clocksource")
        && result == b"hpet\n"
    {
        warn!(
            "\nWARNING: This system uses the 'hpet' clocksource, which can \
                slow down strobealign significantly. If possible, prefer 'tsc' instead.\n"
        );
    }
}

#[cfg(test)]
mod test {
    use super::Args;
    use super::estimate_read_length;
    use super::xopen;

    use strobealign::io::reads::PeekableSequenceReader;
    use strobealign::io::reads::open_reads;

    #[test]
    fn verify_cli() {
        use clap::CommandFactory;
        Args::command().debug_assert()
    }

    #[test]
    fn estimate_read_length_phix_r1() {
        let f = xopen("tests/phix.1.fastq").unwrap();
        let mut reads_reader = PeekableSequenceReader::new(open_reads(f));
        assert_eq!(estimate_read_length(&reads_reader.peek(500).unwrap()), 289);
    }
}
