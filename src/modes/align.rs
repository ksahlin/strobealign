//! Extension alignment mode
//!
//! This is enabled when neither `-x` nor `--aemb` are used.

use std::cmp::{Reverse, min};
use std::collections::hash_map::Entry;
use std::collections::{HashMap, HashSet};
use std::mem;
use std::ops::Range;
use std::time::Instant;

use fastrand::Rng;
use log::trace;
use memchr::memmem;

use crate::aligner::Aligner;
use crate::aligner::{AlignmentInfo, hamming_align, hamming_distance};
use crate::chain::Chain;
use crate::chainer::Anchor;
use crate::cigar::{Cigar, CigarOperation};
use crate::details::{AlignmentDetails, ChainDetails, Details};
use crate::duplications::split_duplications;
use crate::hit::HitsDetails;
use crate::index::StrobemerIndex;
use crate::insertsize::{IMPROPER_PAIR_PENALTY10, IMPROPER_PAIR_PENALTY20, InsertSizeDistribution};
use crate::io::record::SequenceRecord;
use crate::io::sam::{
    MREVERSE, MUNMAP, PAIRED, PROPER_PAIR, READ1, READ2, REVERSE, SECONDARY, SUPPLEMENTARY,
    SamRecord, UNMAP,
};
use crate::mapq::{
    AlignmentSummary, ChainSummary, MapqModel, bwa_mapq, dp_max, match_and_block_length,
};
use crate::mcsstrategy::McsStrategy;
use crate::modes::mapping_quality;
use crate::read::Read;
use crate::refseq::{ContigPosition, RefSequence};
use crate::revcomp::reverse_complement;
use crate::seeding::SeedingParameters;
use crate::supplementary::get_supplementary_alignment;

const MAX_PAIR_CHAINS: usize = 1000;

#[derive(Debug)]
pub struct MappingParameters {
    pub max_secondary: usize,
    pub secondary_threshold: f32,
    pub max_supplementary_gap: usize,
    pub min_supplementary_score: u32,
    pub max_supplementary_overlap: f32,
    pub supplementary: bool,
    pub dropoff_threshold: f32,
    pub rescue_distance: usize,
    pub max_tries: usize,
    pub mcs_strategy: McsStrategy,
    pub output_unmapped: bool,
    pub use_ssw: bool,
    pub min_duplication_length: usize,
    pub min_duplication_matches: f32,
    pub duplication_band: usize,
    /// Formula for the single-end mapping quality
    pub mapq_model: MapqModel,
    /// Stop extending chains after the second one once a perfect alignment
    /// was found
    pub perfect_hit_stop: bool,
    /// Lower bound for the competing chain score in the fallback of the
    /// bwa MAPQ model (same as the chaining `min_chain_score`)
    pub min_chain_score: f32,
}

impl Default for MappingParameters {
    fn default() -> Self {
        MappingParameters {
            max_secondary: 0,
            secondary_threshold: 0.95,
            max_supplementary_gap: 50,
            min_supplementary_score: 80,
            max_supplementary_overlap: 0.5,
            supplementary: true,
            dropoff_threshold: 0.5,
            rescue_distance: 100,
            max_tries: 20,
            mcs_strategy: McsStrategy::default(),
            output_unmapped: true,
            use_ssw: false,
            min_duplication_length: 50,
            min_duplication_matches: 0.80,
            duplication_band: 20,
            mapq_model: MapqModel::default(),
            perfect_hit_stop: true,
            min_chain_score: 40.0,
        }
    }
}

/// Representation of how a query was aligned against the reference
/// (mostly reference coordinate and CIGAR). This is later converted to
/// SAM format.
///
/// This uses contig-relative ("unflattened") coordinates because the
/// conversion from the flat position needs to be done anyway before aligning
/// to ensure we don’t align across contigs.
#[derive(Debug, Clone)]
pub struct Alignment {
    pub contig_id: usize,
    pub contig_start: usize,
    pub cigar: Cigar,
    pub edit_distance: usize,
    pub soft_clip_left: usize,
    pub soft_clip_right: usize,
    pub score: u32,
    pub ref_span: usize,
    pub is_revcomp: bool,
    /// Whether a gapped alignment function was used to obtain this alignment
    /// (even if true, the alignment can still be without gaps)
    pub gapped: bool,

    /// Number of anchors used
    pub anchors: usize,

    /// Number of anchors removed because of hash collison
    pub collisions: usize,
}

impl Alignment {
    fn global_edit_distance(&self) -> usize {
        self.edit_distance + self.soft_clip_left + self.soft_clip_right
    }

    fn sam_cigar(&self, cigar_eqx: bool) -> Cigar {
        let mut cigar = Cigar::new();
        cigar.push(CigarOperation::Softclip, self.soft_clip_left);
        cigar.extend(&self.cigar);
        cigar.push(CigarOperation::Softclip, self.soft_clip_right);

        if cigar_eqx { cigar } else { cigar.with_m() }
    }

    fn sa_entry(&self, refseq: &RefSequence, mapq: u8, cigar_eqx: bool) -> String {
        format!(
            "{},{},{},{},{},{};",
            refseq.names[self.contig_id],
            self.contig_start + 1,
            if self.is_revcomp { '-' } else { '+' },
            self.sam_cigar(cigar_eqx),
            mapq,
            self.edit_distance,
        )
    }
}

/// An alignment with its mapping quality.
pub struct AlignmentWithMapq {
    pub alignment: Alignment,
    pub mapq: u8,
}

impl AlignmentWithMapq {
    fn sa_entry(&self, refseq: &RefSequence, cigar_eqx: bool) -> String {
        self.alignment.sa_entry(refseq, self.mapq, cigar_eqx)
    }
}

fn build_sa_tags(
    alignments: &[AlignmentWithMapq],
    refseq: &RefSequence,
    cigar_eqx: bool,
) -> Vec<Option<String>> {
    if alignments.len() < 2 {
        return vec![None; alignments.len()];
    }

    let mut entries = Vec::with_capacity(alignments.len());
    for alignment in alignments {
        entries.push(alignment.sa_entry(refseq, cigar_eqx));
    }

    let mut tags = Vec::with_capacity(alignments.len());
    for i in 0..entries.len() {
        let mut tag = String::new();
        for (j, entry) in entries.iter().enumerate() {
            if i != j {
                tag.push_str(entry);
            }
        }
        tags.push(Some(tag));
    }

    tags
}

impl AlignmentDetails {
    pub fn add_alignment(&mut self, alignment: &Alignment) {
        self.tried_alignment += 1;
        self.gapped += alignment.gapped as usize;
        self.collisions += alignment.collisions;
        self.anchors += alignment.anchors;
    }
}

#[derive(Debug, Clone, Copy, PartialEq)]
enum PairStatus {
    Proper { insert_size: usize },
    NotProper,
}

impl PairStatus {
    pub fn is_proper(&self) -> bool {
        *self != Self::NotProper
    }
}

#[derive(Debug, Clone, Copy, PartialEq)]
enum AlignmentStatus {
    Primary,
    Secondary,
    Supplementary,
}

/// Conversion of an Alignment into a SamRecord
#[derive(Default)]
pub struct SamOutput {
    cigar_eqx: bool,
    show_details: bool,
    rg_id: Option<String>,
    fastq_comments: bool,
}

impl SamOutput {
    pub fn new(
        show_details: bool,
        cigar_eqx: bool,
        rg_id: Option<String>,
        fastq_comments: bool,
    ) -> Self {
        SamOutput {
            cigar_eqx,
            show_details,
            rg_id,
            fastq_comments,
        }
    }

    fn make_record(
        &self,
        alignment: Option<&Alignment>,
        refseq: &RefSequence,
        record: &SequenceRecord,
        mapq: u8,
        alignment_status: AlignmentStatus,
        details: Details,
    ) -> SamRecord {
        match alignment {
            Some(alignment) => self.make_mapped_record(
                alignment,
                refseq,
                record,
                mapq,
                alignment_status,
                details.clone(),
                None,
            ),
            None => self.make_unmapped_record(record, details.clone()),
        }
    }

    /// Convert the alignment into a SamRecord
    fn make_mapped_record(
        &self,
        alignment: &Alignment,
        refseq: &RefSequence,
        record: &SequenceRecord,
        mut mapq: u8,
        alignment_status: AlignmentStatus,
        details: Details,
        sa_tag: Option<String>,
    ) -> SamRecord {
        let mut flags = 0;

        if alignment.is_revcomp {
            flags |= REVERSE;
        }
        match alignment_status {
            AlignmentStatus::Primary => {}
            AlignmentStatus::Secondary => {
                mapq = 0;
                flags |= SECONDARY;
            }
            AlignmentStatus::Supplementary => flags |= SUPPLEMENTARY,
        }

        let query_sequence = if alignment.is_revcomp {
            reverse_complement(&record.sequence)
        } else {
            record.sequence.clone()
        };
        let query_qualities = if alignment.is_revcomp {
            if let Some(mut qualities) = record.qualities.clone() {
                qualities.reverse();
                Some(qualities)
            } else {
                None
            }
        } else {
            record.qualities.clone()
        };
        let reference_name = Some(refseq.names[alignment.contig_id].clone());
        let pos = Some(ContigPosition(alignment.contig_start as u32));
        let details = if self.show_details {
            Some(details)
        } else {
            None
        };
        let cigar = Some(alignment.sam_cigar(self.cigar_eqx));
        let extra = if self.fastq_comments {
            record.comment.clone()
        } else {
            None
        };
        SamRecord {
            query_name: record.name.clone(),
            flags,
            reference_name,
            pos,
            mapq,
            cigar,
            query_sequence: Some(query_sequence),
            query_qualities,
            edit_distance: Some(alignment.edit_distance as u32),
            alignment_score: Some(alignment.score),
            sa_tag,
            details,
            rg_id: self.rg_id.clone(),
            extra,
            ..SamRecord::default()
        }
    }

    fn make_unmapped_record(&self, record: &SequenceRecord, details: Details) -> SamRecord {
        let details = if self.show_details {
            Some(details)
        } else {
            None
        };
        let extra = if self.fastq_comments {
            record.comment.clone()
        } else {
            None
        };
        SamRecord {
            query_name: record.name.clone(),
            flags: UNMAP,
            query_sequence: Some(record.sequence.clone()),
            query_qualities: record.qualities.clone(),
            details,
            rg_id: self.rg_id.clone(),
            extra,
            ..SamRecord::default()
        }
    }

    fn make_unmapped_pair(
        &self,
        records: [&SequenceRecord; 2],
        details: &[Details; 2],
    ) -> [SamRecord; 2] {
        let mut sam_records = [
            self.make_unmapped_record(records[0], details[0].clone()),
            self.make_unmapped_record(records[1], details[1].clone()),
        ];
        sam_records[0].flags |= PAIRED | READ1 | MUNMAP;
        sam_records[1].flags |= PAIRED | READ2 | MUNMAP;

        sam_records
    }

    /// Create two SAM records, one for each end of a paired-end read.
    /// At least one of the reads must have an `Alignment`
    /// (use `make_unmapped_pair` otherwise).
    /// No unmapped secondary alignments are returned (this is the only case
    /// for which the returned vector can have one element).
    fn make_paired_records(
        &self,
        alignments: [Option<&Alignment>; 2],
        refseq: &RefSequence,
        records: [&SequenceRecord; 2],
        mapq: [u8; 2],
        details: &[Details; 2],
        alignment_status: AlignmentStatus,
        pair_status: PairStatus,
    ) -> Vec<SamRecord> {
        assert!(alignments[0].is_some() || alignments[1].is_some());
        // Create single-end records ...
        let mut sam_records = vec![
            self.make_record(
                alignments[0],
                refseq,
                records[0],
                mapq[0],
                alignment_status,
                details[0].clone(),
            ),
            self.make_record(
                alignments[1],
                refseq,
                records[1],
                mapq[1],
                alignment_status,
                details[1].clone(),
            ),
        ];
        // ... then make them paired
        sam_records[0].flags |= READ1;
        sam_records[1].flags |= READ2;

        for i in 0..2 {
            // Flags
            sam_records[i].flags |= PAIRED;
            if pair_status.is_proper() {
                sam_records[i].flags |= PROPER_PAIR;
            }
            if let Some(mate) = alignments[1 - i] {
                if mate.is_revcomp {
                    sam_records[i].flags |= MREVERSE;
                }

                // PNEXT (position of mate)
                sam_records[i].mate_pos = Some(ContigPosition(mate.contig_start as u32));

                // RNEXT (reference name of mate)
                sam_records[i].mate_reference_name = Some(refseq.names[mate.contig_id].clone());
                if let Some(this) = alignments[i] {
                    // both aligned

                    if this.contig_id == mate.contig_id {
                        // aligned to same reference
                        sam_records[i].mate_reference_name = Some("=".to_string());

                        // TLEN
                        let template_length = if mate.contig_start > this.contig_start {
                            (mate.contig_start - this.contig_start + mate.ref_span) as isize
                        } else if this.contig_start > mate.contig_start {
                            -((this.contig_start - mate.contig_start + this.ref_span) as isize)
                        } else if i == 0 {
                            -(mate.ref_span as isize)
                        } else {
                            this.ref_span as isize
                        };
                        sam_records[i].template_len = Some(template_length as i32);
                    }
                } else {
                    // The SAM specification recommends: "For a[n] unmapped paired-end or
                    // mate-pair read whose mate is mapped, the unmapped read should have
                    // RNAME and POS identical to its mate."
                    sam_records[i].mate_reference_name = Some("=".to_string());
                    sam_records[i].reference_name = Some(refseq.names[mate.contig_id].clone());
                    sam_records[i].pos = Some(ContigPosition(mate.contig_start as u32));
                }
            } else {
                // mate unmapped

                sam_records[i].flags |= MUNMAP;
                // Set RNAME and POS identical to mate
                if let Some(this) = alignments[i] {
                    sam_records[i].mate_reference_name = Some("=".to_string());
                    sam_records[i].mate_pos = Some(ContigPosition(this.contig_start as u32));
                }
            }
        }

        // Avoid unmapped secondary alignments
        if alignment_status == AlignmentStatus::Secondary {
            if !sam_records[1].is_mapped() {
                sam_records.pop();
            } else if !sam_records[0].is_mapped() {
                sam_records.swap_remove(0);
            }
        }

        sam_records
    }
}

/// Align a single-end read to the reference and return SAM records
pub fn align_single_end_read(
    record: &SequenceRecord,
    index: &StrobemerIndex,
    refseq: &RefSequence,
    mapping_parameters: &MappingParameters,
    sam_output: &SamOutput,
    hits_details: HitsDetails,
    chain_details: ChainDetails,
    chains: &mut [Chain],
    aligner: &Aligner,
    rng: &mut Rng,
) -> (Vec<SamRecord>, Details) {
    let repeat_fraction = if hits_details.total_hits() > 0 {
        hits_details.total_filtered() as f64 / hits_details.total_hits() as f64
    } else {
        0.0
    };
    let mut details = Details::new(hits_details, chain_details);

    let timer = Instant::now();
    if chains.is_empty() {
        return (
            vec![sam_output.make_unmapped_record(record, details.clone())],
            details,
        );
    }
    let mut sam_records = Vec::new();
    let mut alignments = Vec::new();
    let chain_max = chains[0].clone();
    let mut best_edit_distance = usize::MAX;
    let mut best_score = 0;
    let mut best_index = 0;
    let mut second_best_score = 0;
    let mut alignments_with_best_score = 0;
    let mut best_alignment = None;

    let read = Read::new(&record.sequence);
    let use_bwa_mapq = mapping_parameters.mapq_model == MapqModel::Bwa;
    // For the bwa MAPQ model: every alignment made, and the chain it came from
    let mut summaries = Vec::new();
    let mut summary_chains = Vec::new();
    let mut best_summary_index = 0;
    let chain_summaries: Vec<ChainSummary> = if use_bwa_mapq {
        chains
            .iter()
            .map(|chain| ChainSummary {
                query_start: chain.query_start,
                query_end: chain.query_end,
                ref_start: chain.ref_start,
                ref_end: chain.ref_end,
                is_revcomp: chain.is_revcomp,
                score: chain.score,
            })
            .collect()
    } else {
        vec![]
    };
    let primary_timer = Instant::now();
    for (tries, (chain_index, chain)) in chains
        .iter_mut()
        .enumerate()
        .filter(|(_, chain)| !chain.is_supplementary)
        .take(mapping_parameters.max_tries)
        .enumerate()
    {
        // Use score-based dropoff: chains are sorted by score.
        let score_dropoff = chain.score / chain_max.score;

        if (mapping_parameters.perfect_hit_stop && tries > 1 && best_edit_distance == 0)
            || score_dropoff < mapping_parameters.dropoff_threshold
        {
            break;
        }
        let Some(alignment) = extend_seed(
            aligner,
            chain,
            refseq,
            &read,
            mapping_parameters.use_ssw,
            index.k(),
        ) else {
            continue;
        };

        // trace_log(mapping_parameters, aligner, &alignment, chain, refseq, &read, index.k());

        details.align.add_alignment(&alignment);

        if use_bwa_mapq {
            let (mlen, blen) = match_and_block_length(&alignment.cigar);
            summaries.push(AlignmentSummary {
                contig_id: alignment.contig_id,
                contig_start: alignment.contig_start,
                ref_span: alignment.ref_span,
                is_revcomp: alignment.is_revcomp,
                query_start: alignment.soft_clip_left,
                query_end: record.sequence.len() - alignment.soft_clip_right,
                dp_max: dp_max(&alignment.cigar, &aligner.scores),
                mlen,
                blen,
                chain_score: chain.score,
                chain_query_start: chain.query_start,
                chain_query_end: chain.query_end,
            });
            summary_chains.push(chain_index);
        }

        if alignment.score >= best_score {
            second_best_score = best_score;
            let mut update_best = false;
            if alignment.score > best_score {
                alignments_with_best_score = 1;
                update_best = true;
            } else {
                assert_eq!(alignment.score, best_score);
                // Two or more alignments have the same best score - count them
                alignments_with_best_score += 1;

                // Pick one randomly using reservoir sampling
                if rng.u32(..alignments_with_best_score) == 0 {
                    update_best = true;
                }
            }
            if update_best {
                best_summary_index = summaries.len().saturating_sub(1);
                best_score = alignment.score;
                best_alignment = Some(alignment.clone());
                best_index = alignments.len();
                if mapping_parameters.max_secondary == 0 {
                    best_edit_distance = alignment.global_edit_distance();
                }
            }
        } else if alignment.score > second_best_score {
            second_best_score = alignment.score;
        }
        if mapping_parameters.max_secondary > 0 {
            alignments.push(alignment);
        }
    }
    details.align.time_extend_primary += primary_timer.elapsed().as_secs_f64();

    let Some(best_alignment) = best_alignment else {
        return (
            vec![sam_output.make_unmapped_record(record, details.clone())],
            details,
        );
    };
    let mapq = match mapping_parameters.mapq_model {
        MapqModel::Strobealign => {
            (60 * (best_score - second_best_score)).div_ceil(best_score) as u8
        }
        MapqModel::Bwa => bwa_mapq(
            &summaries,
            best_summary_index,
            &chain_summaries,
            Some(summary_chains[best_summary_index]),
            record.sequence.len(),
            &aligner.scores,
            mapping_parameters.min_chain_score,
            repeat_fraction,
        ),
    };

    let supplementary = if mapping_parameters.supplementary {
        let supplementary_timer = Instant::now();
        let supplementary = get_supplementary_alignment(
            aligner,
            refseq,
            &read,
            index.k(),
            &best_alignment,
            chains,
            mapping_parameters,
            &mut details.align,
        );
        details.align.time_extend_supplementary += supplementary_timer.elapsed().as_secs_f64();
        supplementary
    } else {
        None
    };

    let mut reported = vec![AlignmentWithMapq {
        alignment: best_alignment,
        mapq,
    }];
    reported.extend(supplementary);
    let reported = split_duplications(
        aligner,
        refseq,
        &read,
        reported,
        mapping_parameters,
        &mut details.align,
    );
    let mut sa_tags = build_sa_tags(&reported, refseq, sam_output.cigar_eqx);

    for i in 0..reported.len() {
        let status = if i == 0 {
            AlignmentStatus::Primary
        } else {
            AlignmentStatus::Supplementary
        };
        sam_records.push(sam_output.make_mapped_record(
            &reported[i].alignment,
            refseq,
            record,
            reported[i].mapq,
            status,
            details.clone(),
            sa_tags[i].take(),
        ));
    }

    // Secondary alignments
    if mapping_parameters.max_secondary > 0 {
        // Remove the primary alignment
        alignments.swap_remove(best_index);

        // Highest score first
        alignments.sort_by_key(|k| Reverse(k.score));

        // Output secondary alignments
        //let max_out = min(alignments.len(), mapping_parameters.max_secondary + 1);
        let min_secondary_score = mapping_parameters.secondary_threshold * best_score as f32;
        for alignment in alignments.iter().take(mapping_parameters.max_secondary) {
            if (alignment.score as f32) < min_secondary_score {
                break;
            }
            sam_records.push(sam_output.make_mapped_record(
                alignment,
                refseq,
                record,
                mapq,
                AlignmentStatus::Secondary,
                details.clone(),
                None,
            ));
        }
    }
    details.align.time_extend = timer.elapsed().as_secs_f64();

    (sam_records, details)
}

// output piecewise vs SSW alignments for debugging
#[allow(unused)]
fn trace_log(
    mapping_parameters: &MappingParameters,
    aligner: &Aligner,
    alignment: &Alignment,
    chain: &mut Chain,
    refseq: &RefSequence,
    read: &Read,
    k: usize,
) {
    if !log::log_enabled!(log::Level::Trace) {
        return;
    }

    let (mut ssw, mut pw) = if !mapping_parameters.use_ssw {
        (
            extend_seed(aligner, chain, refseq, read, true, k).unwrap(),
            alignment.clone(),
        )
    } else {
        (
            alignment.clone(),
            extend_seed(aligner, chain, refseq, read, false, k).unwrap(),
        )
    };
    // manually adds the soft clips
    let mut cigar = Cigar::new();
    cigar.push(CigarOperation::Softclip, pw.soft_clip_left);
    cigar.extend(&pw.cigar);
    cigar.push(CigarOperation::Softclip, pw.soft_clip_right);
    pw.cigar = cigar;

    let mut cigar = Cigar::new();
    cigar.push(CigarOperation::Softclip, ssw.soft_clip_left);
    cigar.extend(&ssw.cigar);
    cigar.push(CigarOperation::Softclip, ssw.soft_clip_right);
    ssw.cigar = cigar;

    trace!("Alignment:[{:?},SSW:{:?},PW:{:?}]", chain.clone(), ssw, pw);
}

/// Extend a chain so that it covers the entire read and return the resulting
/// alignment.
pub fn extend_seed(
    aligner: &Aligner,
    chain: &mut Chain,
    refseq: &RefSequence,
    read: &Read,
    use_ssw: bool,
    k: usize,
) -> Option<Alignment> {
    extend_seed_in_interval(aligner, chain, refseq, read, use_ssw, k, 0..read.len())
}

/// Extend a chain over the given interval of the read (in the chain's
/// orientation) and return the resulting alignment. Read bases outside the
/// interval are soft clipped.
pub fn extend_seed_in_interval(
    aligner: &Aligner,
    chain: &mut Chain,
    refseq: &RefSequence,
    read: &Read,
    use_ssw: bool,
    k: usize,
    read_interval: Range<usize>,
) -> Option<Alignment> {
    let full = if chain.is_revcomp {
        read.rc()
    } else {
        read.seq()
    };
    let start = read_interval.start;
    let query = &full[read_interval];
    let chain_start = chain.query_start.saturating_sub(start);
    let chain_end = chain.query_end.saturating_sub(start).min(query.len());
    let (contig_id, contig_start) = refseq.unflatten(chain.ref_start);
    let contig_start = contig_start.0 as usize;
    let contig_end = contig_start + chain.ref_span();
    let contig = refseq.contig(contig_id);
    assert!(contig_end <= contig.len());

    let projected_start = contig_start.saturating_sub(chain_start);
    let projected_end = min(contig_end + (query.len() - chain_end), contig.len());

    let try_hamming = || -> Option<AlignmentInfo> {
        if projected_start + query.len() != projected_end {
            return None;
        }

        let segment = contig.decode(projected_start, projected_end);
        if let Some(hamming_dist) = hamming_distance(query, &segment)
            && (hamming_dist as f32 / query.len() as f32) < 0.05
        {
            let info = hamming_align(
                query,
                &segment,
                aligner.scores.match_,
                aligner.scores.mismatch,
                aligner.scores.end_bonus,
            )
            .expect("hamming_dist was successful, this should be as well");

            Some(info)
        } else {
            None
        }
    };

    let mut collisions = 0;
    let mut n_anchors = 0;

    let (result_start, mut info, gapped) = if let Some(info) = try_hamming() {
        // ungapped worked fine, no need to do gapped alignment
        (projected_start + info.ref_start, info, false)
    } else if use_ssw {
        let padding = read.len() / 10;
        let decode_start = projected_start.saturating_sub(padding);
        let decode_end = min(projected_end + padding, contig.len());
        let segment = contig.decode(decode_start, decode_end);
        let info = aligner.align(query, &segment)?;

        (decode_start + info.ref_start, info, true)
    } else {
        // Decode the reference region needed by the piecewise aligner.
        // Use a generous range so all anchor-relative slices stay in bounds.
        let padding = read.len() / 10;
        let decode_start = contig_start.saturating_sub(query.len() + padding);
        let decode_end = (contig_end + query.len() + padding).min(contig.len());
        let segment = contig.decode(decode_start, decode_end);
        let adjusted_anchors: Vec<Anchor> = chain
            .anchors
            .iter()
            .filter_map(|a| {
                let ref_start = a.ref_start() - decode_start - refseq.starts.0[contig_id];
                // Remove anchors outside the interval
                let query_start = a.query_start().checked_sub(start)?;
                if query_start + k > query.len() {
                    return None;
                }
                // Skip anchors resulting from hash collisions
                if query[query_start..query_start + k] == segment[ref_start..ref_start + k] {
                    Some(Anchor::new(ref_start, query_start))
                } else {
                    collisions += 1;

                    None
                }
            })
            .collect();
        n_anchors = adjusted_anchors.len();
        let info = aligner.align_piecewise(query, &segment, &adjusted_anchors, padding)?;

        (decode_start + info.ref_start, info, true)
    };

    Some(Alignment {
        cigar: mem::take(&mut info.cigar),
        edit_distance: info.edit_distance,
        soft_clip_left: start + info.query_start,
        soft_clip_right: full.len() - start - info.query_end,
        score: info.score,
        contig_id,
        contig_start: result_start,
        ref_span: info.ref_span(),
        is_revcomp: chain.is_revcomp,
        gapped,
        collisions,
        anchors: n_anchors,
    })
}

// TODO alignment statistics
/// Align a paired-end read pair to the reference and return SAM records
pub fn align_paired_end_read(
    r1: &SequenceRecord,
    r2: &SequenceRecord,
    refseq: &RefSequence,
    mapping_parameters: &MappingParameters,
    sam_output: &SamOutput,
    seeding_parameters: &SeedingParameters,
    insert_size_distribution: &mut InsertSizeDistribution,
    hits_details: [HitsDetails; 2],
    chain_details: [ChainDetails; 2],
    chains_pair: &mut [Vec<Chain>; 2],
    aligner: &Aligner,
    rng: &mut Rng,
) -> (Vec<SamRecord>, Details) {
    let mut details = [
        Details::new(hits_details[0].clone(), chain_details[0].clone()),
        Details::new(hits_details[1].clone(), chain_details[1].clone()),
    ];
    let timer = Instant::now();
    let read1 = Read::new(&r1.sequence); // TODO pass r1, r2 to extend_paired_seeds instead
    let read2 = Read::new(&r2.sequence);
    let (alignment_pairs, mut adetails) = extend_paired_seeds(
        aligner,
        chains_pair,
        &read1,
        &read2,
        seeding_parameters.syncmer.k,
        refseq,
        mapping_parameters.dropoff_threshold,
        insert_size_distribution,
        mapping_parameters.max_tries,
        mapping_parameters.use_ssw,
    );
    details[0].align += mem::take(&mut adetails[0]);
    details[1].align += mem::take(&mut adetails[1]);
    let mut sam_records = Vec::new();

    match alignment_pairs {
        // Typical case: both reads map uniquely and form a proper pair.
        // Then the mapping quality is computed based on the chains.
        AlignedPairs::Proper((alignment1, alignment2)) => {
            let pair_status = is_proper_pair(&alignment1, &alignment2, insert_size_distribution);
            if let PairStatus::Proper { insert_size } = pair_status
                && insert_size_distribution.sample_size < 400
                && alignment1.edit_distance + alignment2.edit_distance < 3
            {
                insert_size_distribution.update(insert_size);
            }

            let mapq1 = mapping_quality(&chains_pair[0]);
            let mapq2 = mapping_quality(&chains_pair[1]);

            details[0].align.best_alignments = 1;
            details[1].align.best_alignments = 1;

            sam_records.extend(sam_output.make_paired_records(
                [Some(&alignment1), Some(&alignment2)],
                refseq,
                [r1, r2],
                [mapq1, mapq2],
                &details,
                AlignmentStatus::Primary,
                pair_status,
            ));
        }
        AlignedPairs::WithScores(mut alignment_pairs) => {
            alignment_pairs.sort_by(|a, b| b.score.partial_cmp(&a.score).unwrap());
            deduplicate_scored_pairs(&mut alignment_pairs);

            // If there are multiple top-scoring alignments (all with the same score),
            // pick one randomly and move it to the front.
            let i = count_best_alignment_pairs(&alignment_pairs);
            details[0].align.best_alignments = i;
            details[1].align.best_alignments = i;
            if i > 1 {
                let random_index = rng.usize(..i);
                alignment_pairs.swap(0, random_index);
            }

            // Compute per-read MAPQ.
            let mapqs = {
                // When a single non-proper pair survives (the a_indv_max fallback used
                // when the two reads map to different chromosomes), the joint
                // alignment_quality would return 60 even for reads with
                // multiple equally-good alternative chains. Use chain-based quality
                // instead, exactly as the Proper fast path already does.
                if alignment_pairs.len() == 1
                    && is_proper_pair_opt(
                        alignment_pairs[0].alignment1.as_ref(),
                        alignment_pairs[0].alignment2.as_ref(),
                        insert_size_distribution,
                    ) == PairStatus::NotProper
                {
                    [
                        mapping_quality(&chains_pair[0]),
                        mapping_quality(&chains_pair[1]),
                    ]
                } else {
                    let joint = alignment_quality(&alignment_pairs, |ap| ap.score as f32);

                    [joint, joint]
                }
            };

            sam_records.extend(aligned_pairs_to_sam(
                &alignment_pairs,
                sam_output,
                refseq,
                mapping_parameters.max_secondary,
                mapping_parameters.secondary_threshold as f64,
                r1,
                r2,
                insert_size_distribution,
                &details,
                mapqs,
            ));
        }
    }

    let mut details_both = details[0].clone();
    details_both += details[1].clone();
    details_both.align.time_extend = timer.elapsed().as_secs_f64();

    (sam_records, details_both)
}

#[derive(Debug)]
enum AlignedPairs {
    Proper((Alignment, Alignment)),
    WithScores(Vec<ScoredAlignmentPair>),
}

/// Given two lists of chains for the two reads in a pair, pair them up and
/// compute base-level alignments
fn extend_paired_seeds(
    aligner: &Aligner,
    chains: &mut [Vec<Chain>; 2],
    read1: &Read,
    read2: &Read,
    k: usize,
    refseq: &RefSequence,
    dropoff: f32,
    insert_size_distribution: &InsertSizeDistribution,
    max_tries: usize,
    use_ssw: bool,
) -> (AlignedPairs, [AlignmentDetails; 2]) {
    let mut details = [AlignmentDetails::default(), AlignmentDetails::default()];

    if chains[0].is_empty() && chains[1].is_empty() {
        // None of the reads have any chains
        return (AlignedPairs::WithScores(vec![]), details);
    }

    if !chains[0].is_empty() && chains[1].is_empty() {
        // Only read 1 has any chains: attempt to rescue read 2
        let (pairs, details) = rescue_read(
            read2,
            read1,
            aligner,
            refseq,
            &mut chains[0],
            max_tries,
            dropoff,
            k,
            insert_size_distribution,
            use_ssw,
        );

        return (AlignedPairs::WithScores(pairs), details);
    }

    if chains[0].is_empty() && !chains[1].is_empty() {
        // Only read 2 has any chains: attempt to rescue read 1
        let (mut pairs, mut details) = rescue_read(
            read1,
            read2,
            aligner,
            refseq,
            &mut chains[1],
            max_tries,
            dropoff,
            k,
            insert_size_distribution,
            use_ssw,
        );
        details.swap(0, 1);
        for pair in &mut pairs {
            mem::swap(&mut pair.alignment1, &mut pair.alignment2);
        }

        return (AlignedPairs::WithScores(pairs), details);
    }

    // Both reads have chains
    assert!(!chains[0].is_empty() && !chains[1].is_empty());

    // Deal with the typical case that both reads map uniquely and form a proper pair
    if top_dropoff(&chains[0]) < dropoff
        && top_dropoff(&chains[1]) < dropoff
        && is_proper_chain_pair(&chains[0][0], &chains[1][0], insert_size_distribution)
    {
        let mut ch_max1 = chains[0][0].clone();
        let mut ch_max2 = chains[1][0].clone();

        let alignment1 = extend_seed(aligner, &mut ch_max1, refseq, read1, use_ssw, k);
        let alignment2 = extend_seed(aligner, &mut ch_max2, refseq, read2, use_ssw, k);
        if let (Some(alignment1), Some(alignment2)) = (alignment1, alignment2) {
            details[0].add_alignment(&alignment1);
            details[1].add_alignment(&alignment2);

            return (AlignedPairs::Proper((alignment1, alignment2)), details);
        }
        // TODO what if one of the alignments is None?
    }

    // Do a full search for highest-scoring pair
    // Get top hit counts for all locations.
    // The joint hit count is the sum of hits of the two mates.
    // Then align as long as score dropoff or cnt < 20

    let reads = [read1, read2];
    // Cache for already computed alignments. Maps chain ids to alignments.
    let mut alignment_cache = [HashMap::new(), HashMap::new()];

    // These keep track of the alignments that would be best if we treated
    // the paired-end read as two single-end reads.
    let mut a_indv_max = [None, None];
    for i in 0..2 {
        a_indv_max[i] = extend_seed(aligner, &mut chains[i][0], refseq, reads[i], use_ssw, k);
        details[i].tried_alignment += 1;
        details[i].gapped += a_indv_max[i].as_ref().map_or(0, |a| a.gapped as usize);
        alignment_cache[i].insert(chains[i][0].id, a_indv_max[i].clone());
    }

    // Turn pairs of high-scoring chains into pairs of alignments
    let chain_pairs =
        get_best_scoring_chain_pairs(&chains[0], &chains[1], insert_size_distribution);
    let mut alignment_pairs = vec![];
    let max_score = chain_pairs[0].score;
    for chain_pair in chain_pairs {
        let score_ = chain_pair.score;
        let chainsp = [chain_pair.chain1, chain_pair.chain2];
        let score_dropoff = score_ / max_score;

        if alignment_pairs.len() >= max_tries || score_dropoff < dropoff {
            break;
        }

        // Get alignments for the two chains, either by computing the alignment,
        // retrieving it from the cache or by attempting a rescue (if the chain
        // actually is a dummy, that is, only the partner is available)

        let mut alignments = [None, None];
        for i in 0..2 {
            let alignment;
            if let Some(mut this_chain) = chainsp[i].clone() {
                if let Entry::Vacant(e) = alignment_cache[i].entry(this_chain.id) {
                    alignment = extend_seed(aligner, &mut this_chain, refseq, reads[i], use_ssw, k);
                    details[i].tried_alignment += 1;
                    details[i].gapped += alignment.as_ref().map_or(0, |a| a.gapped as usize);
                    e.insert(alignment.clone());
                } else {
                    alignment = alignment_cache[i].get(&this_chain.id).unwrap().clone();
                }
            } else {
                let other_chain = chainsp[1 - i].clone().unwrap();
                alignment = rescue_align(
                    aligner,
                    &other_chain,
                    refseq,
                    reads[i],
                    insert_size_distribution,
                    k,
                );
                if alignment.is_some() {
                    details[i].mate_rescue += 1;
                    details[i].tried_alignment += 1;
                }
            }
            if alignment.as_ref().map_or(0, |a| a.score)
                > a_indv_max[i].as_ref().map_or(0, |a| a.score)
            {
                a_indv_max[i] = alignment.clone();
            }
            alignments[i] = alignment.clone();
        }

        if alignments[0].is_none() || alignments[1].is_none() {
            continue;
        }
        let a1 = alignments[0].as_ref().unwrap();
        let a2 = alignments[1].as_ref().unwrap();
        let r1_r2 = a2.is_revcomp
            && !a1.is_revcomp
            && (a1.contig_start <= a2.contig_start)
            && insert_size_distribution.is_proper10usize(a2.contig_start - a1.contig_start); // r1 ---> <---- r2
        let r2_r1 = a1.is_revcomp
            && !a2.is_revcomp
            && (a2.contig_start <= a1.contig_start)
            && insert_size_distribution.is_proper10usize(a1.contig_start - a2.contig_start); // r2 ---> <---- r1

        let combined_score = if r1_r2 || r2_r1 {
            // Treat as a pair
            let x = a1.contig_start.abs_diff(a2.contig_start);
            a1.score as f64 + a2.score as f64 + insert_size_distribution.proper_pair_bonus2(x)
        } else {
            // Treat as two single-end reads
            a1.score as f64 + a2.score as f64 + IMPROPER_PAIR_PENALTY20
        };

        let aln_pair = ScoredAlignmentPair {
            score: combined_score,
            alignment1: Some(a1.clone()),
            alignment2: Some(a2.clone()),
        };
        alignment_pairs.push(aln_pair);
    }

    // Finally, add highest scores of both mates as individually mapped
    if let (Some(a1), Some(a2)) = (&a_indv_max[0], &a_indv_max[1]) {
        let combined_score = a1.score as f64 + a2.score as f64 + IMPROPER_PAIR_PENALTY20;
        alignment_pairs.push(ScoredAlignmentPair {
            score: combined_score,
            alignment1: Some(a1.clone()),
            alignment2: Some(a2.clone()),
        });
    }

    (AlignedPairs::WithScores(alignment_pairs), details)
}

/// Align a pair of reads for which only one has chains. For the other, rescue
/// is attempted by aligning it locally.
fn rescue_read(
    read2: &Read, // read to be rescued
    read1: &Read, // read that has chains
    aligner: &Aligner,
    refseq: &RefSequence,
    chains1: &mut [Chain],
    max_tries: usize,
    dropoff: f32,
    k: usize,
    insert_size_distribution: &InsertSizeDistribution,
    use_ssw: bool,
) -> (Vec<ScoredAlignmentPair>, [AlignmentDetails; 2]) {
    let mut details = [AlignmentDetails::default(), AlignmentDetails::default()];
    let max_score1 = chains1[0].score;

    let mut alignments1 = vec![];
    let mut alignments2 = vec![];
    for chain in chains1.iter_mut().take(max_tries) {
        // Use score-based dropoff for consistency with the sort key (chains are sorted by score).
        let score_dropoff1 = chain.score / max_score1;
        // only consider top hits (as minimap2 does) and break if below dropoff cutoff.
        if score_dropoff1 < dropoff {
            break;
        }
        if let Some(alignment) = extend_seed(aligner, chain, refseq, read1, use_ssw, k) {
            details[0].add_alignment(&alignment);
            alignments1.push(alignment);

            let a2 = rescue_align(aligner, chain, refseq, read2, insert_size_distribution, k);
            if a2.is_some() {
                details[1].mate_rescue += 1;
            }
            alignments2.push(a2);
        }
    }

    let mut pairs = vec![];
    for a1 in alignments1 {
        for a2 in &alignments2 {
            if let Some(a2) = a2 {
                let dist = a1.contig_start.abs_diff(a2.contig_start);
                let mut score = (a1.score + a2.score) as f32;
                score += if (a1.is_revcomp ^ a2.is_revcomp)
                    && insert_size_distribution.is_proper4(dist)
                {
                    insert_size_distribution.proper_pair_bonus_nomax(dist)
                } else {
                    IMPROPER_PAIR_PENALTY10
                };
                pairs.push(ScoredAlignmentPair {
                    score: score as f64,
                    alignment1: Some(a1.clone()),
                    alignment2: Some(a2.clone()),
                });
            } else {
                let score = (a1.score as f64) - 10.0;
                pairs.push(ScoredAlignmentPair {
                    score,
                    alignment1: Some(a1.clone()),
                    alignment2: None,
                });
            }
        }
    }

    (pairs, details)
}

/// Align a read to the reference given the mapping location of its mate.
fn rescue_align(
    aligner: &Aligner,
    mate_chain: &Chain,
    refseq: &RefSequence,
    read: &Read,
    insert_size_distribution: &InsertSizeDistribution,
    k: usize,
) -> Option<Alignment> {
    let read_len = read.len();

    let (contig_id, contig_start) = refseq.unflatten(mate_chain.ref_start);
    let contig_start = contig_start.0 as usize;
    let contig_end = contig_start + mate_chain.ref_span();
    let contig = refseq.contig(contig_id);
    assert!(contig_end <= contig.len());

    let (read_seq, segment_start, segment_end) = if mate_chain.is_revcomp {
        let projected_start = contig_start.saturating_sub(mate_chain.query_start);
        (
            read.seq(),
            projected_start.saturating_sub(insert_size_distribution.five_sigma() as usize),
            projected_start + read_len / 2, // at most half read overlap
        )
    } else {
        let projected_end = contig_end + read_len - mate_chain.query_end;
        (
            read.rc(),                                  // mate is rc since fr orientation
            projected_end.saturating_sub(read_len / 2), // at most half read overlap
            projected_end + insert_size_distribution.five_sigma() as usize,
        )
    };

    let segment_start = segment_start.min(contig.len());
    let segment_end = segment_end.min(contig.len());

    if segment_end < segment_start + k {
        //        std::cerr << "RESCUE: Caught Bug3! ref start: " << ref_start << " ref end: " << ref_end << " ref len:  " << ref_len << std::endl;
        return None;
    }
    let segment = contig.decode(segment_start, segment_end);

    if !has_shared_substring(read_seq, &segment, k) {
        return None;
    }
    let info = aligner.align(read_seq, &segment);
    if let Some(info) = info {
        Some(Alignment {
            contig_id,
            contig_start: segment_start + info.ref_start,
            edit_distance: info.edit_distance,
            soft_clip_left: info.query_start,
            soft_clip_right: read_len - info.query_end,
            score: info.score,
            ref_span: info.ref_span(),
            cigar: info.cigar,
            is_revcomp: !mate_chain.is_revcomp,
            gapped: true,
            collisions: 0,
            anchors: 0,
        })
    } else {
        None
    }
}

/// Determine (roughly) whether the read sequence has some l-mer (with l = k*2/3)
/// in common with the reference sequence
fn has_shared_substring(read_seq: &[u8], ref_seq: &[u8], k: usize) -> bool {
    let sub_size = 2 * k / 3;
    let step_size = k / 3;
    for i in (0..read_seq.len().saturating_sub(sub_size)).step_by(step_size) {
        let submer = &read_seq[i..i + sub_size];
        if memmem::find(ref_seq, submer).is_some() {
            return true;
        }
    }

    false
}

fn is_proper_pair_opt(
    alignment1: Option<&Alignment>,
    alignment2: Option<&Alignment>,
    insert_size_distribution: &InsertSizeDistribution,
) -> PairStatus {
    match (alignment1, alignment2) {
        (None, None) => PairStatus::NotProper,
        (Some(_), None) => PairStatus::NotProper,
        (None, Some(_)) => PairStatus::NotProper,
        (Some(a1), Some(a2)) => is_proper_pair(a1, a2, insert_size_distribution),
    }
}

/// Return true if the two alignments form a proper pair:
/// on the same contig, in opposite orientations, within the expected insert size.
fn is_proper_pair(
    a1: &Alignment,
    a2: &Alignment,
    insert_size_distribution: &InsertSizeDistribution,
) -> PairStatus {
    let dist = a2.contig_start as isize - a1.contig_start as isize;
    let same_reference = a1.contig_id == a2.contig_id;
    let r1_r2 = !a1.is_revcomp && a2.is_revcomp && dist >= 0; // r1 ---> <---- r2
    let r2_r1 = !a2.is_revcomp && a1.is_revcomp && dist <= 0; // r2 ---> <---- r1
    let rel_orientation_good = r1_r2 || r2_r1;
    let insert_good = insert_size_distribution.is_proper6(dist.unsigned_abs());
    if same_reference && insert_good && rel_orientation_good {
        PairStatus::Proper {
            insert_size: dist.unsigned_abs(),
        }
    } else {
        PairStatus::NotProper
    }
}

fn is_proper_chain_pair(
    chain1: &Chain,
    chain2: &Chain,
    insert_size_distribution: &InsertSizeDistribution,
) -> bool {
    if chain1.ref_contig_start != chain2.ref_contig_start || chain1.is_revcomp == chain2.is_revcomp
    {
        return false;
    }
    let r1_ref_start = chain1.projected_ref_start();
    let r2_ref_start = chain2.projected_ref_start();

    // r1 ---> <---- r2
    let r1_r2 = chain2.is_revcomp
        && (r1_ref_start <= r2_ref_start)
        && insert_size_distribution.is_proper10(r2_ref_start - r1_ref_start);
    // r2 ---> <---- r1
    let r2_r1 = chain1.is_revcomp
        && (r2_ref_start <= r1_ref_start)
        && insert_size_distribution.is_proper10(r1_ref_start - r2_ref_start);

    r1_r2 || r2_r1
}

/// Find high-scoring chains and chain pairs. Proper pairs are preferred, but also
/// high-scoring chains that could not be paired up are returned (these are paired
/// with None in the returned vector).
fn get_best_scoring_chain_pairs(
    chains1: &[Chain],
    chains2: &[Chain],
    insert_size_distribution: &InsertSizeDistribution,
) -> Vec<ChainPair> {
    let mut chain_pairs = vec![];
    if chains1.is_empty() && chains2.is_empty() {
        return chain_pairs;
    }

    // Find chain pairs that appear to be proper pairs
    let mut added_n1 = HashSet::new();
    let mut added_n2 = HashSet::new();
    let mut best_joint_matches = 0;
    for chain1 in chains1.iter().take(MAX_PAIR_CHAINS) {
        for chain2 in chains2.iter().take(MAX_PAIR_CHAINS) {
            let joint_matches = chain1.anchors.len() + chain2.anchors.len();
            if joint_matches < best_joint_matches / 2 {
                break;
            }
            if is_proper_chain_pair(chain1, chain2, insert_size_distribution) {
                chain_pairs.push(ChainPair {
                    score: chain1.score + chain2.score,
                    chain1: Some(chain1.clone()),
                    chain2: Some(chain2.clone()),
                });
                added_n1.insert(chain1.id);
                added_n2.insert(chain2.id);
                best_joint_matches = joint_matches.max(best_joint_matches);
            }
        }
    }

    // Find high-scoring R1 chains that are not part of a proper pair
    if !chains1.is_empty() {
        let best_joint_hits1 = if best_joint_matches > 0 {
            best_joint_matches
        } else {
            chains1[0].anchors.len()
        };
        for chain1 in chains1 {
            if chain1.anchors.len() < best_joint_hits1 / 2 {
                break;
            }
            if added_n1.contains(&chain1.id) {
                continue;
            }
            chain_pairs.push(ChainPair {
                score: chain1.score,
                chain1: Some(chain1.clone()),
                chain2: None,
            });
        }
    }

    // Find high-scoring R2 chains that are not part of a proper pair
    if !chains2.is_empty() {
        let best_joint_hits2 = if best_joint_matches > 0 {
            best_joint_matches
        } else {
            chains2[0].anchors.len()
        };
        for chain2 in chains2 {
            if chain2.anchors.len() < best_joint_hits2 / 2 {
                break;
            }
            if added_n2.contains(&chain2.id) {
                continue;
            }
            chain_pairs.push(ChainPair {
                score: chain2.score,
                chain1: None,
                chain2: Some(chain2.clone()),
            });
        }
    }
    chain_pairs.sort_by(|a, b| b.score.total_cmp(&a.score));

    chain_pairs
}

#[derive(Debug)]
struct ChainPair {
    pub score: f32,
    pub chain1: Option<Chain>,
    pub chain2: Option<Chain>,
}

#[derive(Debug, Clone)]
struct ScoredAlignmentPair {
    score: f64,
    alignment1: Option<Alignment>,
    alignment2: Option<Alignment>,
}

/// Remove consecutive identical alignment pairs and leave only the first.
fn deduplicate_scored_pairs(pairs: &mut Vec<ScoredAlignmentPair>) {
    // TODO use Vec::dedup(_by...)
    if pairs.len() < 2 {
        return;
    }

    fn is_same(a1: Option<&Alignment>, a2: Option<&Alignment>) -> bool {
        match (a1, a2) {
            (None, Some(_)) => false,
            (Some(_), None) => false,
            (None, None) => true,
            (Some(a1), Some(a2)) => {
                a1.contig_start == a2.contig_start && a1.contig_id == a2.contig_id
            }
        }
    }
    let mut k = 0;
    let mut j = 1;
    for i in 1..pairs.len() {
        if !is_same(pairs[k].alignment1.as_ref(), pairs[i].alignment1.as_ref())
            || !is_same(pairs[k].alignment2.as_ref(), pairs[i].alignment2.as_ref())
        {
            pairs[j] = pairs[i].clone();
            j += 1;
            k = i;
        }
    }
    pairs.truncate(j);
}

fn count_best_alignment_pairs(pairs: &[ScoredAlignmentPair]) -> usize {
    if pairs.is_empty() {
        0
    } else {
        pairs
            .iter()
            .take_while(|x| x.score == pairs[0].score)
            .count()
    }
}

fn aligned_pairs_to_sam(
    high_scores: &[ScoredAlignmentPair],
    sam_output: &SamOutput,
    refseq: &RefSequence,
    max_secondary: usize,
    secondary_threshold: f64,
    record1: &SequenceRecord,
    record2: &SequenceRecord,
    insert_size_distribution: &InsertSizeDistribution,
    details: &[Details; 2],
    mapqs: [u8; 2],
) -> Vec<SamRecord> {
    let mut records = vec![];
    if high_scores.is_empty() {
        records.extend(sam_output.make_unmapped_pair([record1, record2], details));
        return records;
    }

    let best_aln_pair = &high_scores[0];

    if max_secondary == 0 {
        let alignment1 = &best_aln_pair.alignment1;
        let alignment2 = &best_aln_pair.alignment2;

        let pair_status = is_proper_pair_opt(
            alignment1.as_ref(),
            alignment2.as_ref(),
            insert_size_distribution,
        );
        records.extend(sam_output.make_paired_records(
            [alignment1.as_ref(), alignment2.as_ref()],
            refseq,
            [record1, record2],
            mapqs,
            details,
            AlignmentStatus::Primary,
            pair_status,
        ));
    } else {
        let mut alignment_status = AlignmentStatus::Primary;
        let s_max = best_aln_pair.score;
        // Expressed as a maximum allowed drop from the best score rather than as
        // `s_score >= secondary_threshold * s_max`, since `s_max` can be negative.
        let max_drop = (1.0 - secondary_threshold) * s_max.abs();
        // The primary pair is the first element here, so take one more than the
        // requested number of secondaries.
        for aln_pair in high_scores.iter().take(max_secondary.saturating_add(1)) {
            let alignment1 = &aln_pair.alignment1;
            let alignment2 = &aln_pair.alignment2;
            let s_score = aln_pair.score;
            if s_max - s_score <= max_drop {
                let pair_status = is_proper_pair_opt(
                    alignment1.as_ref(),
                    alignment2.as_ref(),
                    insert_size_distribution,
                );
                let effective_mapqs = if alignment_status == AlignmentStatus::Primary {
                    mapqs
                } else {
                    [0, 0]
                };
                records.extend(sam_output.make_paired_records(
                    [alignment1.as_ref(), alignment2.as_ref()],
                    refseq,
                    [record1, record2],
                    effective_mapqs,
                    details,
                    alignment_status,
                    pair_status,
                ));
            } else {
                break;
            }
            alignment_status = AlignmentStatus::Secondary;
        }
    }

    records
}

fn alignment_quality<T, F>(items: &[T], score: F) -> u8
where
    F: Fn(&T) -> f32,
{
    if items.len() <= 1 {
        return 60;
    }

    let score1 = score(&items[0]);
    let score2 = score(&items[1]);

    if score1 > 0.0 && score2 > 0.0 {
        (score1 - score2).min(60.0) as u8
    } else if score1 > 0.0 && score2 <= 0.0 {
        60
    } else {
        1
    }
}

/// compute dropoff of the first (top) chain
fn top_dropoff(chains: &[Chain]) -> f32 {
    let chain_max = &chains[0];
    if chains.len() > 1 {
        debug_assert!(chain_max.score > 0.0);
        chains[1].score / chain_max.score
    } else {
        0.0
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cigar::Cigar;
    use crate::packed_seq::PackedSeq;
    use crate::refseq::ContigType;
    use std::str::FromStr;

    pub fn make_alignment(contig_start: usize, score: u32, is_revcomp: bool) -> Alignment {
        Alignment {
            contig_id: 0,
            contig_start,
            score,
            is_revcomp,
            edit_distance: 0,
            soft_clip_left: 0,
            soft_clip_right: 0,
            ref_span: 50,
            cigar: Default::default(),
            gapped: false,
            collisions: 0,
            anchors: 0,
        }
    }

    fn dummy_alignment() -> Alignment {
        Alignment {
            contig_id: 0,
            contig_start: 0,
            cigar: Cigar::default(),
            edit_distance: 0,
            soft_clip_left: 0,
            soft_clip_right: 0,
            score: 0,
            ref_span: 0,
            is_revcomp: false,
            gapped: false,
            collisions: 0,
            anchors: 0,
        }
    }

    #[test]
    fn sa_tags_cross_reference_the_other_segments() {
        let refseq = RefSequence::new(
            PackedSeq::from_slice(b""),
            vec![0],
            vec!["chr1".to_string()],
            vec![ContigType::Regular],
        )
        .unwrap();
        let first = Alignment {
            contig_id: 0,
            contig_start: 100,
            cigar: Cigar::from_str("40=").unwrap(),
            edit_distance: 0,
            soft_clip_left: 0,
            soft_clip_right: 70,
            score: 60,
            ref_span: 40,
            is_revcomp: false,
            gapped: false,
            anchors: 0,
            collisions: 0,
        };
        let second = Alignment {
            contig_id: 0,
            contig_start: 10,
            cigar: Cigar::from_str("70=").unwrap(),
            edit_distance: 0,
            soft_clip_left: 40,
            soft_clip_right: 0,
            score: 55,
            ref_span: 70,
            is_revcomp: true,
            gapped: false,
            anchors: 0,
            collisions: 0,
        };

        let alignments = [
            AlignmentWithMapq {
                alignment: first.clone(),
                mapq: 60,
            },
            AlignmentWithMapq {
                alignment: second,
                mapq: 60,
            },
        ];
        let tags = build_sa_tags(&alignments, &refseq, true);
        assert_eq!(tags[0].as_deref(), Some("chr1,11,-,40S70=,60,0;"));
        assert_eq!(tags[1].as_deref(), Some("chr1,101,+,40=70S,60,0;"));

        let only = [AlignmentWithMapq {
            alignment: first,
            mapq: 60,
        }];
        assert_eq!(build_sa_tags(&only, &refseq, true), vec![None]);
    }

    #[test]
    fn count_best_alignment_pairs_works() {
        let mut pairs = vec![];
        fn add_alignment(pairs: &mut Vec<ScoredAlignmentPair>, score: f64) {
            pairs.push(ScoredAlignmentPair {
                score,
                alignment1: Some(dummy_alignment()),
                alignment2: Some(dummy_alignment()),
            });
        }

        assert_eq!(count_best_alignment_pairs(&pairs), 0);
        add_alignment(&mut pairs, 10.0);
        assert_eq!(count_best_alignment_pairs(&pairs), 1);

        add_alignment(&mut pairs, 10.0);
        assert_eq!(count_best_alignment_pairs(&pairs), 2);

        add_alignment(&mut pairs, 5.0);
        assert_eq!(count_best_alignment_pairs(&pairs), 2);

        pairs[1].score = 5.0;
        assert_eq!(count_best_alignment_pairs(&pairs), 1);
    }

    #[test]
    fn deduplicate_scored_pairs_works() {
        let a1 = Some(Alignment {
            contig_start: 1906,
            ..dummy_alignment()
        });
        let a2 = Some(Alignment {
            contig_start: 123,
            ..dummy_alignment()
        });
        let mut alignment_pairs = vec![
            ScoredAlignmentPair {
                score: 733.0,
                alignment1: a1.clone(),
                alignment2: a2.clone(),
            },
            ScoredAlignmentPair {
                score: 724.0,
                alignment1: a1.clone(),
                alignment2: a2.clone(),
            },
        ];
        deduplicate_scored_pairs(&mut alignment_pairs);
        assert_eq!(alignment_pairs.len(), 1);
    }

    #[test]
    fn shared_substring_found() {
        assert!(has_shared_substring(b"ACGTACGTACGT", b"NNNNACGTACNNNN", 9));
    }

    #[test]
    fn shared_substring_not_found() {
        assert!(!has_shared_substring(b"ACGTACGTACGT", b"TTTTTTTTTTTTTT", 9));
    }

    #[test]
    fn shared_substring_empty() {
        assert!(!has_shared_substring(b"", b"ACGT", 9));
    }

    #[test]
    fn shared_substring_shorter_than_submer() {
        assert!(!has_shared_substring(b"ACG", b"ACGACGACG", 9));
    }

    #[test]
    fn has_shared_substring_works() {
        assert!(!has_shared_substring(
            "GGGGGGGGGGGGGGGGG".as_bytes(),
            "TTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTT".as_bytes(),
            20
        ));
    }

    #[test]
    fn is_proper_pair_within_distance() {
        let isd = InsertSizeDistribution::from_mu_and_sigma(300., 50.);
        let a1 = make_alignment(100, 40, false);
        let a2 = make_alignment(350, 40, true);
        assert!(is_proper_pair(&a1, &a2, &isd).is_proper());
    }

    #[test]
    fn is_proper_pair_rev_within_distance() {
        let isd = InsertSizeDistribution::from_mu_and_sigma(300., 50.);
        let a1 = make_alignment(350, 40, true);
        let a2 = make_alignment(100, 40, false);
        assert!(is_proper_pair(&a1, &a2, &isd).is_proper());
    }

    #[test]
    fn is_proper_pair_incompatible() {
        let isd = InsertSizeDistribution::from_mu_and_sigma(300., 50.);
        let a1 = make_alignment(100, 40, false);
        let a2 = make_alignment(350, 40, false);
        assert!(!is_proper_pair(&a1, &a2, &isd).is_proper());
    }

    #[test]
    fn is_proper_pair_too_far() {
        let isd = InsertSizeDistribution::from_mu_and_sigma(300., 50.);
        let a1 = make_alignment(100, 40, false);
        let a2 = make_alignment(10_000, 40, true);
        assert!(!is_proper_pair(&a1, &a2, &isd).is_proper());
    }
}
