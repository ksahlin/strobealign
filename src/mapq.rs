//! minibwa-style mapping quality for single-end reads
//!
//! This follows the short-read MAPQ of minibwa (`mb_set_mapq`):
//!
//! ```text
//! MAPQ = clamp(10·log10(4) · Δ · identity_factor − num_candidates_penalty, 0, 60) · (1 - repeat_fraction)
//!
//! Δ       = (dp_max − dp_max2) / a, where
//! dp_max  = highest running score along the alignment,
//! dp_max2 = highest running score of a competing alignment,
//! a       = match score.
//!
//! 10·log10(4) · Δ represents the likelihood gap between the best and second-best alignments.
//! Intuitively, if the second best alignment has x more mismatches than the best one,
//! then the best alignment is 4^x times more likely to be correct.
//!
//! id              = mlen / blen, where mlen = #matches, blen = #alignment columns
//! identity_factor = (c · id²)², c = 1 if blen < 50 else log(50) / log(blen)
//! This is a coefficient that penalizes short and/or low-identity alignments.
//!
//! num_candidates_penalty = 10·log10(n_sub + 1)
//! n_sub is the number of competing alignments that are nearly as good: dp_max − dp_max2 is
//! at most max(a + mismatch penalty, gap open penalty). The penalty divides the likelihood of
//! the alignment being correct by n_sub + 1.
//!
//! repeat_fraction = fraction of the read's seed lookups filtered as repetitive.
//! In high-copy repeats the equally good copies are often never found, because their seeds were filtered.
//! ```
//!
//! Additionally, a chain can compete with the primary alignment even
//! if it was never extended into an alignment. Its alignment score is
//! estimated from its chain score:
//! ```text
//! estimated_dp_max2 = round(dp_max · min(1, competing_chain_score / primary_chain_score))
//! dp_max2           = max(dp_max2 of the aligned competitors, estimated_dp_max2)
//!
//! primary_chain_score   = score of the chain that was extended into the primary alignment.
//! competing_chain_score = highest score among the competing chains. A chain competes if
//!                         - it is not the primary chain,
//!                         - it does not overlap the primary chain on the reference
//!                           on the same strand, and
//!                         - it overlaps the primary chain on the query by at least
//!                           0.5 of the shorter of the two query intervals.
//!                         Chains that were extended into alignments compete as well.
//!
//! Chain competitors do not count towards n_sub.
//! ```
//!
//! When there is no competitor at all (aligned or chain, or dp_max2 ≤ 0),
//! minibwa/minimap2's fallback chain-based formula is used in place
//! of 10·log10(4) · Δ · identity_factor:
//! ```text
//! 40 · min(1, primary_chain_score / (0.1 · read_len)) · id · (1 − min(1, 40 / primary_chain_score)) · ln(dp_max / a)
//! ```
//!
//! Differences to minibwa:
//! - minibwa uses c = 3 = ⌊ln 50⌋ in identity_factor, because of an integer truncation.
//! - dp_max uses affine gap cost, while minibwa charges one fixed cost per gap.
//! - minibwa has no repeat_scale

use std::fmt::{Display, Formatter};
use std::ops::Range;

use crate::aligner::Scores;
use crate::chain::Chain;
use crate::cigar::{Cigar, CigarOperation, OpLen};
use crate::modes::align::Alignment;

/// Formula for the mapping quality of single-end reads
#[derive(Default, Debug, PartialEq, Eq, Copy, Clone, clap::ValueEnum)]
pub enum MapqModel {
    /// 60 · (S1 − S2) / S1, where S1 and S2 are the best and second-best alignment scores
    Strobealign,

    /// minibwa-style: Phred-scaled score gap to the best competing alignment with various coefficients
    #[default]
    Bwa,
}

impl Display for MapqModel {
    fn fmt(&self, f: &mut Formatter<'_>) -> std::fmt::Result {
        match self {
            MapqModel::Strobealign => write!(f, "strobealign"),
            MapqModel::Bwa => write!(f, "bwa"),
        }
    }
}

const MAX_MAPQ: f64 = 60.0;
/// Two alignments (or chains) compete if they overlap on the query by at least
/// this fraction of the shorter one 
const MASK_LEVEL: f64 = 0.5;
/// Alignments with fewer columns than this are not penalized for their length
/// in identity_factor 
const COEF_LEN: f64 = 50.0;
/// Fraction of the read length the primary chain score must reach to get the
/// full fallback MAPQ
const MIN_CHAIN_COVERAGE: f64 = 0.1;
/// Factor that converts the log-ratio of chain scores into the fallback MAPQ
const CHAIN_COEF: f64 = 40.0;
/// Competing chain score assumed by the fallback formula, which is used when
/// there is no competitor
const MIN_CHAIN_SCORE: f64 = 40.0;

/// The properties of an alignment needed to compute the MAPQ.
#[derive(Debug, Clone, PartialEq)]
pub struct AlignmentSummary {
    pub contig_id: usize,
    pub contig_start: usize,
    pub ref_span: usize,
    pub is_revcomp: bool,
    /// Aligned part of the query (soft clips excluded)
    pub query_start: usize,
    pub query_end: usize,
    /// Highest running score along the alignment
    pub dp_max: i32,
    /// Number of matching columns
    pub mlen: usize,
    /// Number of alignment columns
    pub blen: usize,
    /// Score of the chain that was extended into this alignment
    pub chain_score: f32,
    pub chain_query_start: usize,
    pub chain_query_end: usize,
}

impl AlignmentSummary {
    /// Returns the summary of `alignment`
    pub fn new(alignment: &Alignment, chain: &Chain, read_len: usize, scores: &Scores) -> Self {
        let (mlen, blen) = match_and_block_length(&alignment.cigar);
        AlignmentSummary {
            contig_id: alignment.contig_id,
            contig_start: alignment.contig_start,
            ref_span: alignment.ref_span,
            is_revcomp: alignment.is_revcomp,
            query_start: alignment.soft_clip_left,
            query_end: read_len - alignment.soft_clip_right,
            dp_max: dp_max(&alignment.cigar, scores),
            mlen,
            blen,
            chain_score: chain.score,
            chain_query_start: chain.query_start,
            chain_query_end: chain.query_end,
        }
    }

    /// Returns the aligned query interval
    fn query(&self) -> Range<usize> {
        self.query_start..self.query_end
    }

    /// Returns the query interval of the chain that was extended into this alignment
    fn chain_query(&self) -> Range<usize> {
        self.chain_query_start..self.chain_query_end
    }

    /// Returns the fraction of alignment columns that are matches (0 if there are none)
    fn identity(&self) -> f64 {
        if self.blen == 0 {
            0.0
        } else {
            self.mlen as f64 / self.blen as f64
        }
    }

    /// Returns whether both summaries describe the same alignment
    fn is_same_alignment(&self, other: &AlignmentSummary) -> bool {
        self.contig_id == other.contig_id
            && self.contig_start == other.contig_start
            && self.ref_span == other.ref_span
            && self.is_revcomp == other.is_revcomp
            && self.query_start == other.query_start
            && self.query_end == other.query_end
    }
}

/// The properties of a chain that the MAPQ depends on
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ChainSummary {
    pub query_start: usize,
    pub query_end: usize,
    pub ref_start: usize,
    pub ref_end: usize,
    pub is_revcomp: bool,
    pub score: f32,
}

impl From<&Chain> for ChainSummary {
    fn from(chain: &Chain) -> Self {
        ChainSummary {
            query_start: chain.query_start,
            query_end: chain.query_end,
            ref_start: chain.ref_start,
            ref_end: chain.ref_end,
            is_revcomp: chain.is_revcomp,
            score: chain.score,
        }
    }
}

impl ChainSummary {
    /// Returns the query interval of the chain
    fn query(&self) -> Range<usize> {
        self.query_start..self.query_end
    }

    /// Returns whether both chains are on the same strand and overlap on the reference
    fn overlaps_on_reference(&self, other: &ChainSummary) -> bool {
        self.is_revcomp == other.is_revcomp
            && self.ref_start < other.ref_end
            && other.ref_start < self.ref_end
    }
}

/// Returns the highest running score along the alignment
fn dp_max(cigar: &Cigar, scores: &Scores) -> i32 {
    let mut score = 0i32;
    let mut max = 0i32;
    for OpLen { op, len } in cigar.iter() {
        let len = len as i32;
        match op {
            CigarOperation::Eq => {
                score += scores.match_ as i32 * len;
                max = max.max(score);
            }
            CigarOperation::X => score -= scores.mismatch as i32 * len,
            CigarOperation::Insertion | CigarOperation::Deletion => {
                score -= scores.gap_open as i32 + (len - 1) * scores.gap_extend as i32
            }
            _ => {}
        }
        score = score.max(0);
    }
    max
}

/// Returns the number of matching columns (=) and the number of all alignment
/// columns (=, X, M, I, D)
fn match_and_block_length(cigar: &Cigar) -> (usize, usize) {
    let mut mlen = 0;
    let mut blen = 0;
    for OpLen { op, len } in cigar.iter() {
        match op {
            CigarOperation::Eq => {
                mlen += len;
                blen += len;
            }
            CigarOperation::X
            | CigarOperation::Match
            | CigarOperation::Insertion
            | CigarOperation::Deletion => blen += len,
            _ => {}
        }
    }
    (mlen, blen)
}

/// Returns whether two query intervals overlap by at least MASK_LEVEL of the
/// shorter one
fn overlaps(a: Range<usize>, b: Range<usize>) -> bool {
    let overlap = a.end.min(b.end).saturating_sub(a.start.max(b.start));
    let shorter = a.len().min(b.len());
    overlap > 0 && overlap as f64 >= MASK_LEVEL * shorter as f64
}

/// Returns the Phred-scaled likelihood ratio of two alignments 
fn gap_mapq(delta: f64) -> f64 {
    10.0 * 4f64.log10() * delta
}

/// Returns length/identity factor for the best alignment
fn length_factor(blen: usize, identity: f64) -> f64 {
    let blen = blen as f64;
    let c = if blen < COEF_LEN {
        1.0
    } else {
        COEF_LEN.log10() / blen.log10()
    };
    let x = c * identity * identity;
    x * x
}

/// Returns the penalty for `n_sub` competing alignments 
fn near_best_penalty(n_sub: usize) -> f64 {
    10.0 * ((n_sub + 1) as f64).log10()
}

/// Returns the MAPQ computed from the primary chain score, 
/// which is used when there is no competitor
fn fallback_mapq(
    primary_chain_score: f64,
    dp_max: i32,
    identity: f64,
    read_len: usize,
    a: f64,
) -> f64 {
    if primary_chain_score <= 0.0 || dp_max <= 0 {
        return 0.0;
    }
    let coverage_scale = (primary_chain_score / (MIN_CHAIN_COVERAGE * read_len as f64)).min(1.0);
    let ratio = (MIN_CHAIN_SCORE / primary_chain_score).min(1.0);
    CHAIN_COEF * coverage_scale * identity * (1.0 - ratio) * (dp_max as f64 / a).ln()
}

/// Returns the mapping quality of `alignments[primary]`, computed with the
/// formula described in the module documentation.
///
/// - `alignments`: all alignments made for the read
/// - `chains`: all chains of the read, including those that were not extended
/// - `primary_chain`: index of the chain extended into the
///   primary alignment
/// - `repeat_fraction`: fraction of the read's seed lookups filtered as repetitive
pub fn bwa_mapq(
    alignments: &[AlignmentSummary],
    primary: usize,
    chains: &[ChainSummary],
    primary_chain: Option<usize>,
    read_len: usize,
    scores: &Scores,
    repeat_fraction: f64,
) -> u8 {
    let best = &alignments[primary];
    let a = scores.match_ as f64;
    let sub_diff = (scores.match_ as i32 + scores.mismatch as i32).max(scores.gap_open as i32);

    // Get and score aligned competitors
    let competitor_scores = alignments
        .iter()
        .filter(|other| !best.is_same_alignment(other) && overlaps(best.query(), other.query()))
        .map(|other| other.dp_max);
    let mut dp_max2 = competitor_scores.clone().max();
    let n_sub = competitor_scores
        .filter(|&score| best.dp_max - score <= sub_diff)
        .count();

    // Get and score chain-only competitors
    let primary_chain = primary_chain.map(|i| chains[i]);
    let competing_chain_score = chains
        .iter()
        .filter(|chain| {
            !primary_chain.is_some_and(|p| p.overlaps_on_reference(chain))
                && overlaps(best.chain_query(), chain.query())
        })
        .map(|chain| chain.score)
        .reduce(f32::max);
    let primary_chain_score = best.chain_score as f64;
    if primary_chain_score > 0.0
        && let Some(competing_chain_score) = competing_chain_score
    {
        let ratio = (competing_chain_score as f64 / primary_chain_score).min(1.0);
        dp_max2 = dp_max2.max(Some((best.dp_max as f64 * ratio).round() as i32));
    }

    // Compute MAPQ
    let identity = best.identity();
    let mapq = match dp_max2 {
        Some(dp_max2) if dp_max2 > 0 && best.dp_max > 0 => {
            let delta = (best.dp_max - dp_max2).max(0) as f64 / a;
            gap_mapq(delta) * length_factor(best.blen, identity)
        }
        _ => fallback_mapq(primary_chain_score, best.dp_max, identity, read_len, a),
    };
    let mapq = (mapq - near_best_penalty(n_sub)).clamp(0.0, MAX_MAPQ);
    let mapq = mapq * (1.0 - repeat_fraction.clamp(0.0, 1.0));
    mapq.round() as u8
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::str::FromStr;

    fn summary(
        query_start: usize,
        query_end: usize,
        dp_max: i32,
        mlen: usize,
        blen: usize,
    ) -> AlignmentSummary {
        AlignmentSummary {
            contig_id: 0,
            contig_start: 1000 + dp_max as usize,
            ref_span: query_end - query_start,
            is_revcomp: false,
            query_start,
            query_end,
            dp_max,
            mlen,
            blen,
            chain_score: (query_end - query_start) as f32,
            chain_query_start: query_start,
            chain_query_end: query_end,
        }
    }

    fn chain(query_start: usize, query_end: usize, score: f32, ref_start: usize) -> ChainSummary {
        ChainSummary {
            query_start,
            query_end,
            ref_start,
            ref_end: ref_start + query_end - query_start,
            is_revcomp: false,
            score,
        }
    }

    #[test]
    fn dp_max_and_lengths_of_example_alignment() {
        let cigar = Cigar::from_str("10=1X8=1I6=1D11=").unwrap();
        let scores = Scores::default();
        assert_eq!(dp_max(&cigar, &scores), 38);
        assert_eq!(match_and_block_length(&cigar), (35, 38));
    }

    #[test]
    fn dp_max_resets_at_zero() {
        let cigar = Cigar::from_str("1=3X5=").unwrap();
        assert_eq!(dp_max(&cigar, &Scores::default()), 10);
    }

    #[test]
    fn dp_max_long_gap_costs_open_plus_extensions() {
        let cigar = Cigar::from_str("20=5D20=").unwrap();
        assert_eq!(dp_max(&cigar, &Scores::default()), 64);
    }

    #[test]
    fn length_factor_has_no_jump_at_50() {
        assert_eq!(length_factor(49, 1.0), 1.0);
        assert!((length_factor(50, 1.0) - 1.0).abs() < 1e-12);
        let f150 = length_factor(150, 1.0);
        assert!((f150 - 0.6096).abs() < 1e-3, "{f150}");
    }

    #[test]
    fn worked_example() {
        let alignments = vec![summary(3, 40, 38, 35, 38), summary(3, 40, 22, 30, 38)];
        let mapq = bwa_mapq(&alignments, 0, &[], None, 40, &Scores::default(), 0.0);
        assert_eq!(mapq, 35);
    }

    #[test]
    fn tie_gives_zero() {
        let alignments = vec![
            summary(0, 150, 300, 150, 150),
            summary(0, 150, 300, 150, 150),
        ];
        let mut other = alignments.clone();
        other[1].contig_start += 5000;
        assert_eq!(
            bwa_mapq(&other, 0, &[], None, 150, &Scores::default(), 0.0),
            0
        );
    }

    #[test]
    fn one_mismatch_gap_at_150bp() {
        let mut alignments = vec![
            summary(0, 150, 300, 150, 150),
            summary(0, 150, 290, 149, 150),
        ];
        alignments[1].contig_start += 5000;
        assert_eq!(
            bwa_mapq(&alignments, 0, &[], None, 150, &Scores::default(), 0.0),
            15
        );
    }

    #[test]
    fn identical_alignment_is_not_a_competitor() {
        let alignments = vec![
            summary(0, 150, 300, 150, 150),
            summary(0, 150, 300, 150, 150),
        ];
        // No aligned competitor, no other chain → fallback with MIN_CHAIN_SCORE = 40
        let mapq = bwa_mapq(&alignments, 0, &[], None, 150, &Scores::default(), 0.0);
        assert_eq!(mapq, 60);
    }

    #[test]
    fn non_overlapping_hit_is_not_a_competitor() {
        // second hit covers another part of the read (chimeric)
        let alignments = vec![
            summary(0, 100, 200, 100, 100),
            summary(85, 150, 130, 65, 65),
        ];
        let chains = [chain(0, 100, 100.0, 0), chain(85, 150, 65.0, 1000)];
        let mapq = bwa_mapq(
            &alignments,
            0,
            &chains,
            Some(0),
            150,
            &Scores::default(),
            0.0,
        );
        assert_eq!(mapq, 60);
    }

    #[test]
    fn competing_chain_without_alignment() {
        let alignments = vec![summary(0, 150, 300, 150, 150)];
        let chains = [chain(0, 150, 150.0, 0), chain(0, 150, 147.0, 1000)];
        let mapq = bwa_mapq(
            &alignments,
            0,
            &chains,
            Some(0),
            150,
            &Scores::default(),
            0.0,
        );
        assert_eq!(mapq, 11);
    }

    #[test]
    fn near_best_hits_are_penalized() {
        let mut alignments = vec![summary(0, 150, 300, 150, 150)];
        for i in 0..3 {
            let mut s = summary(0, 150, 250, 145, 150);
            s.contig_start += 1000 * (i + 1);
            alignments.push(s);
        }
        assert_eq!(
            bwa_mapq(&alignments, 0, &[], None, 150, &Scores::default(), 0.0),
            60
        );
        for s in alignments.iter_mut().skip(1) {
            s.dp_max = 290;
        }
        assert_eq!(
            bwa_mapq(&alignments, 0, &[], None, 150, &Scores::default(), 0.0),
            12
        );
    }

    #[test]
    fn chain_at_primary_locus_is_not_a_competitor() {
        let alignments = vec![summary(0, 150, 300, 150, 150)];
        let chains = [chain(0, 150, 150.0, 0), chain(0, 80, 147.0, 10)];
        let mapq = bwa_mapq(
            &alignments,
            0,
            &chains,
            Some(0),
            150,
            &Scores::default(),
            0.0,
        );
        assert_eq!(mapq, 60);
    }

    #[test]
    fn chain_competitor_estimates_dp_max2() {
        // aligned competitor far below, unextended chain at 0.9 of primary_chain_score
        let mut alignments = vec![
            summary(0, 150, 300, 150, 150),
            summary(0, 150, 200, 130, 150),
        ];
        alignments[0].chain_score = 100.0;
        alignments[1].contig_start += 5000;
        let chains = [
            chain(0, 150, 100.0, 0),
            chain(0, 150, 50.0, 5000),
            chain(0, 150, 90.0, 9000),
        ];
        let mapq = bwa_mapq(
            &alignments,
            0,
            &chains,
            Some(0),
            150,
            &Scores::default(),
            0.0,
        );
        assert_eq!(mapq, 55);
    }

    #[test]
    fn repeat_fraction_scales_mapq() {
        let alignments = vec![summary(0, 150, 300, 150, 150)];
        assert_eq!(
            bwa_mapq(&alignments, 0, &[], None, 150, &Scores::default(), 0.75),
            15
        );
    }
}
