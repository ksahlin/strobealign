use std::error::Error;
use std::fs::read;
use std::io::Write;

use assert_cmd::{self, Command};
use flate2::Compression;
use flate2::write::GzEncoder;
use predicates::prelude::*;
use temp_file::TempFileBuilder;

fn cmd() -> Command {
    Command::new(assert_cmd::cargo::cargo_bin!())
}

#[test]
fn cargo_fmt_check() {
    assert!(
        Command::new("cargo")
            .arg("fmt")
            .arg("--check")
            .assert()
            .try_success()
            .is_ok(),
        "'cargo fmt --check' failed, please run 'cargo fmt'"
    );
}

#[test]
fn fail_without_arguments() {
    let mut cmd = cmd();
    cmd.assert().failure();
}

#[test]
fn fail_with_unknown_argument() {
    let mut cmd = cmd();
    cmd.arg("-G").assert().failure();
}

/// A scoring scheme the aligner cannot use must be reported, not panicked on, and must be
/// rejected before the reference is indexed.
#[test]
fn fail_gracefully_on_unusable_scoring_scheme() {
    for args in [
        ["-O", "100"].as_slice(),          // exceeds the kernel's 8-bit lanes
        ["-O", "1", "-E", "5"].as_slice(), // gap open below gap extend
        ["-L", "3000000000"].as_slice(),   // end bonus past i32
    ] {
        let mut cmd = cmd();
        cmd.args(args)
            .args(["tests/phix.fasta", "tests/phix.1.fastq"])
            .assert()
            .failure()
            .stderr(predicate::str::contains("Invalid scoring scheme"))
            .stderr(predicate::str::contains("panicked").not())
            .stderr(predicate::str::contains("Total time indexing").not());
    }
}

/// The bound belongs to the piecewise kernel, so --ssw must still accept a scheme that only the
/// kernel cannot represent.
#[test]
fn accept_any_scoring_scheme_with_ssw() {
    let mut cmd = cmd();
    cmd.args(["--ssw", "-O", "100"])
        .args(["tests/phix.fasta", "tests/phix.1.fastq"])
        .assert()
        .success()
        .stderr(predicate::str::contains("Invalid scoring scheme").not())
        .stderr(predicate::str::contains("panicked").not());
}

#[test]
fn success_when_printing_help() {
    let mut cmd = cmd();
    cmd.arg("--help").assert().success();
    cmd.arg("-h").assert().success();
}

/// Without --eqx, there must be no = and X CIGAR operators
#[test]
fn single_end_sam_m_cigar() {
    let mut cmd = cmd();
    let p = cmd.args(["tests/phix.fasta", "tests/phix.1.fastq"]);
    let a = p.assert().success();
    let stdout = &a.get_output().stdout;
    for line in str::from_utf8(stdout).unwrap().lines() {
        if line.as_bytes()[0] == b'@' {
            continue;
        }
        let fields: Vec<&str> = line.split('\t').collect();
        let cigar = fields[5];
        assert!(cigar.find('=').is_none());
        assert!(cigar.find('X').is_none());
    }
}

#[test]
fn single_end_sam() {
    // TODO -v
    let expected = String::from_utf8(read("tests/phix.se.sam").unwrap()).unwrap();
    let mut cmd = cmd();
    let p = cmd.args([
        "--chunk-size=3",
        "--no-PG",
        "--eqx",
        "--details",
        "--rg-id=1",
        "--rg=SM:sample",
        "--rg=LB:library",
        "tests/phix.fasta",
        "tests/phix.1.fastq",
    ]);
    let a = p.assert();
    a.success().stdout(predicate::str::diff(expected));
}

#[test]
fn paired_end_sam() {
    let expected = String::from_utf8(read("tests/phix.pe.sam").unwrap()).unwrap();
    let mut cmd = cmd();
    let p = cmd.args([
        "--no-PG",
        "--eqx",
        "--details",
        "--rg-id=1",
        "--rg=SM:sample",
        "--rg=LB:library",
        "tests/phix.fasta",
        "tests/phix.1.fastq",
        "tests/phix.2.fastq",
    ]);
    let a = p.assert();
    a.success().stdout(predicate::str::diff(expected));
}

#[test]
fn compressed_reference() -> Result<(), Box<dyn Error>> {
    let mut cmd = cmd();
    let fasta_contents = read("tests/phix.fasta")?;
    let mut encoder = GzEncoder::new(Vec::new(), Compression::fast());
    encoder.write_all(&fasta_contents)?;
    let compressed_fasta = encoder.finish()?;
    let tmp = TempFileBuilder::new()
        .suffix(".gz")
        .build()?
        .with_contents(&compressed_fasta)?;

    cmd.args([
        tmp.path().as_os_str().to_str().unwrap(),
        "tests/empty.fastq",
    ])
    .assert()
    .success();

    Ok(())
}

#[test]
fn fail_when_create_index_is_used_without_read_length() {
    // Create index requires -r or reads file
    cmd()
        .args(["--create-index", "tests/phix.fasta"])
        .assert()
        .failure();
}

/// A malformed FASTQ file must be reported as an error, not panicked on
#[test]
fn fail_gracefully_on_malformed_reads() {
    let reads = read("tests/phix.1.fastq").unwrap();
    let malformed = [&reads[..], b"garbage\n"].concat();
    cmd()
        .args(["-r", "150", "-t", "3", "tests/phix.fasta", "-"])
        .write_stdin(malformed)
        .assert()
        .code(1)
        .stderr(predicate::str::contains(
            "error: FASTQ file cannot be parsed: Record must start with '@', but found 'g'.",
        ))
        .stderr(predicate::str::contains("panicked").not());
}

/// Reads carrying tandem duplications output a primary plus supplementary
/// records with SA:Z tags
#[test]
fn duplication_sam() {
    let expected = String::from_utf8(read("tests/phix.dup.sam").unwrap()).unwrap();
    let mut cmd = cmd();
    let p = cmd.args([
        "--no-PG",
        "--eqx",
        "--details",
        "--dl=50",
        "tests/phix.fasta",
        "tests/phix.dup.fastq",
    ]);
    let a = p.assert();
    a.success().stdout(predicate::str::diff(expected));
}

/// Mate rescue must not award a proper-pair score bonus to alignments on different contigs.
#[test]
fn rescue_read_requires_same_contig_for_proper_pair() -> Result<(), Box<dyn Error>> {
    fn rand_dna(state: &mut u64, len: usize) -> Vec<u8> {
        const BASES: [u8; 4] = *b"ACGT";
        (0..len)
            .map(|_| {
                *state = state
                    .wrapping_mul(6_364_136_223_846_793_005)
                    .wrapping_add(1);
                BASES[((*state >> 32) & 3) as usize]
            })
            .collect()
    }
    fn flip(b: u8) -> u8 {
        match b {
            b'A' => b'C',
            b'C' => b'G',
            b'G' => b'T',
            _ => b'A',
        }
    }
    fn revcomp(seq: &[u8]) -> Vec<u8> {
        seq.iter()
            .rev()
            .map(|&b| match b {
                b'A' => b'T',
                b'T' => b'A',
                b'C' => b'G',
                _ => b'C',
            })
            .collect()
    }

    let mut rng = 107u64;
    let mut base_a = rand_dna(&mut rng, 6_000);
    let mut base_b = rand_dna(&mut rng, 6_000);
    let hom = rand_dna(&mut rng, 600);
    let r1_seq = &hom[0..150];
    let mut hom_a = hom.clone();
    let mut hom_b = hom.clone();
    hom_b[75] = flip(hom_b[75]);

    let mut r2_fwd = hom[250..400].to_vec();
    for pos in [8, 24, 40, 56, 72, 88, 104, 120, 136] {
        r2_fwd[pos] = flip(r2_fwd[pos]);
    }
    let r2_seq = revcomp(&r2_fwd);

    for pos in [16, 32, 48, 64] {
        hom_a[250 + pos] = flip(hom_a[250 + pos]);
    }

    // Place the homologous locus at the same 0-based offset (500) on both contigs.
    base_a[500..1100].copy_from_slice(&hom_a);
    base_b[500..1100].copy_from_slice(&hom_b);

    let dir = temp_dir::TempDir::new()?;
    let ref_fa = dir.child("ref.fa");
    let r1_fq = dir.child("r1.fq");
    let r2_fq = dir.child("r2.fq");
    let qual = "I".repeat(150);

    std::fs::write(
        &ref_fa,
        format!(
            ">contigA\n{}\n>contigB\n{}\n",
            str::from_utf8(&base_a)?,
            str::from_utf8(&base_b)?
        ),
    )?;
    std::fs::write(
        &r1_fq,
        format!("@sentinel\n{}\n+\n{}\n", str::from_utf8(r1_seq)?, qual),
    )?;
    std::fs::write(
        &r2_fq,
        format!("@sentinel\n{}\n+\n{}\n", str::from_utf8(&r2_seq)?, qual),
    )?;

    let output = cmd()
        .args(["-t", "1", "-A", "2", "-B", "2"])
        .args([&ref_fa, &r1_fq, &r2_fq])
        .assert()
        .success()
        .get_output()
        .stdout
        .clone();

    let mut r1_rname = None;
    let mut r2_rname = None;
    for line in str::from_utf8(&output)?.lines() {
        if line.is_empty() || line.starts_with('@') {
            continue;
        }
        let cols: Vec<&str> = line.split('\t').collect();
        let flag: u16 = cols[1].parse()?;
        if flag & 0x900 != 0 {
            continue;
        }
        if flag & 0x40 != 0 {
            r1_rname = Some(cols[2].to_string());
        } else if flag & 0x80 != 0 {
            r2_rname = Some(cols[2].to_string());
        }
    }

    assert_eq!(r1_rname.as_deref(), Some("contigB"));
    assert_eq!(r2_rname.as_deref(), Some("contigB"));
    Ok(())
}
