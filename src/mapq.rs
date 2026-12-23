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

/// Returns the aligned query interval of `alignment` (soft clips excluded)
fn aligned_query(alignment: &Alignment, read_len: usize) -> Range<usize> {
    alignment.soft_clip_left..read_len - alignment.soft_clip_right
}

/// Returns whether two alignments are the same: same reference interval and
/// same aligned query interval on the same strand.
fn is_same_alignment(a: &Alignment, b: &Alignment) -> bool {
    a.contig_id == b.contig_id
        && a.contig_start == b.contig_start
        && a.ref_span == b.ref_span
        && a.is_revcomp == b.is_revcomp
        && a.soft_clip_left == b.soft_clip_left
        && a.soft_clip_right == b.soft_clip_right
}

/// Returns whether two chains are on the same strand and overlap on the reference
fn overlap_on_reference(a: &Chain, b: &Chain) -> bool {
    a.is_revcomp == b.is_revcomp && a.ref_start < b.ref_end && b.ref_start < a.ref_end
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
    alignments: &[Alignment],
    primary: usize,
    chains: &[Chain],
    primary_chain: usize,
    read_len: usize,
    scores: &Scores,
    repeat_fraction: f64,
) -> u8 {
    let best = &alignments[primary];
    let best_query = aligned_query(best, read_len);
    let dp_max = scores.max_running_score(&best.cigar);
    let a = scores.match_ as f64;
    let sub_diff = (scores.match_ as i32 + scores.mismatch as i32).max(scores.gap_open as i32);

    // Get and score aligned competitors
    let competitor_scores: Vec<i32> = alignments
        .iter()
        .filter(|other| {
            !is_same_alignment(best, other)
                && overlaps(best_query.clone(), aligned_query(other, read_len))
        })
        .map(|other| scores.max_running_score(&other.cigar))
        .collect();
    let mut dp_max2 = competitor_scores.iter().copied().max();
    let n_sub = competitor_scores
        .iter()
        .filter(|&&score| dp_max - score <= sub_diff)
        .count();

    // Get and score chain-only competitors
    let primary_chain = &chains[primary_chain];
    let competing_chain_score = chains
        .iter()
        .filter(|chain| {
            !overlap_on_reference(primary_chain, chain)
                && overlaps(
                    primary_chain.query_start..primary_chain.query_end,
                    chain.query_start..chain.query_end,
                )
        })
        .map(|chain| chain.score)
        .reduce(f32::max);
    let primary_chain_score = primary_chain.score as f64;
    if primary_chain_score > 0.0
        && let Some(competing_chain_score) = competing_chain_score
    {
        let ratio = (competing_chain_score as f64 / primary_chain_score).min(1.0);
        dp_max2 = dp_max2.max(Some((dp_max as f64 * ratio).round() as i32));
    }

    // Compute MAPQ
    let blen = best.cigar.alignment_columns();
    let identity = if blen == 0 {
        0.0
    } else {
        best.cigar.matches() as f64 / blen as f64
    };
    let mapq = match dp_max2 {
        Some(dp_max2) if dp_max2 > 0 && dp_max > 0 => {
            let delta = (dp_max - dp_max2).max(0) as f64 / a;
            gap_mapq(delta) * length_factor(blen, identity)
        }
        _ => fallback_mapq(primary_chain_score, dp_max, identity, read_len, a),
    };
    let mapq = (mapq - near_best_penalty(n_sub)).clamp(0.0, MAX_MAPQ);
    let mapq = mapq * (1.0 - repeat_fraction);
    mapq.round() as u8
}

#[cfg(test)]
mod tests {
    use super::*;

    fn alignment(
        query: Range<usize>,
        read_len: usize,
        cigar: &str,
        contig_start: usize,
    ) -> Alignment {
        Alignment {
            contig_start,
            ref_span: query.len(),
            soft_clip_left: query.start,
            soft_clip_right: read_len - query.end,
            cigar: cigar.parse().unwrap(),
            ..Default::default()
        }
    }

    fn chain(query: Range<usize>, ref_start: usize, score: f32) -> Chain {
        Chain {
            query_start: query.start,
            query_end: query.end,
            ref_start,
            ref_end: ref_start + query.len(),
            score,
            ..Default::default()
        }
    }

    fn mapq(alignments: &[Alignment], chains: &[Chain], read_len: usize) -> u8 {
        bwa_mapq(alignments, 0, chains, 0, read_len, &Scores::default(), 0.0)
    }

    #[test]
    fn length_factor_has_no_jump_at_50() {
        assert_eq!(length_factor(49, 1.0), 1.0);
        assert!((length_factor(50, 1.0) - 1.0).abs() < 1e-12);
        let f150 = length_factor(150, 1.0);
        assert!((f150 - 0.6096).abs() < 1e-3, "{f150}");
    }

    #[test]
    fn score_gap_is_scaled_by_identity_factor() {
        let alignments = [
            alignment(3..40, 40, "10=1X8=1I6=1D11=", 1000),
            alignment(3..40, 40, "11=1X4=1X4=1X4=1X4=1X4=1X", 2000),
        ];
        assert_eq!(mapq(&alignments, &[chain(3..40, 0, 37.0)], 40), 35);
    }

    #[test]
    fn tie_gives_zero() {
        let alignments = [
            alignment(0..150, 150, "150=", 1000),
            alignment(0..150, 150, "150=", 6000),
        ];
        assert_eq!(mapq(&alignments, &[chain(0..150, 0, 150.0)], 150), 0);
    }

    #[test]
    fn competitor_one_mismatch_behind_gives_mapq_15() {
        let alignments = [
            alignment(0..150, 150, "150=", 1000),
            alignment(0..150, 150, "75=1X74=", 6000),
        ];
        assert_eq!(mapq(&alignments, &[chain(0..150, 0, 150.0)], 150), 15);
    }

    #[test]
    fn identical_alignment_is_not_a_competitor() {
        let alignments = [
            alignment(0..150, 150, "150=", 1000),
            alignment(0..150, 150, "150=", 1000),
        ];
        // No aligned competitor, no other chain → fallback with MIN_CHAIN_SCORE = 40
        assert_eq!(mapq(&alignments, &[chain(0..150, 0, 150.0)], 150), 60);
    }

    #[test]
    fn non_overlapping_hit_is_not_a_competitor() {
        // second hit covers another part of the read (chimeric)
        let alignments = [
            alignment(0..100, 150, "100=", 1000),
            alignment(85..150, 150, "65=", 5000),
        ];
        let chains = [chain(0..100, 0, 100.0), chain(85..150, 1000, 65.0)];
        assert_eq!(mapq(&alignments, &chains, 150), 60);
    }

    #[test]
    fn unextended_competing_chain_lowers_mapq() {
        let alignments = [alignment(0..150, 150, "150=", 1000)];
        let chains = [chain(0..150, 0, 150.0), chain(0..150, 1000, 147.0)];
        assert_eq!(mapq(&alignments, &chains, 150), 11);
    }

    #[test]
    fn near_best_hits_are_penalized() {
        let primary = alignment(0..150, 150, "150=", 1000);
        let chains = [chain(0..150, 0, 150.0)];

        let mut alignments = vec![primary.clone()];
        for i in 1..=3 {
            alignments.push(alignment(0..150, 150, "125=25X", 1000 + 1000 * i));
        }
        assert_eq!(mapq(&alignments, &chains, 150), 60);

        let mut alignments = vec![primary];
        for i in 1..=3 {
            alignments.push(alignment(0..150, 150, "75=1X74=", 1000 + 1000 * i));
        }
        assert_eq!(mapq(&alignments, &chains, 150), 12);
    }

    #[test]
    fn chain_at_primary_locus_is_not_a_competitor() {
        let alignments = [alignment(0..150, 150, "150=", 1000)];
        let chains = [chain(0..150, 0, 150.0), chain(0..80, 10, 147.0)];
        assert_eq!(mapq(&alignments, &chains, 150), 60);
    }

    #[test]
    fn chain_competitor_estimates_dp_max2() {
        // aligned competitor far below, unextended chain at 0.9 of primary_chain_score
        let alignments = [
            alignment(0..150, 150, "150=", 1000),
            alignment(0..150, 150, "100=50X", 6000),
        ];
        let chains = [
            chain(0..150, 0, 100.0),
            chain(0..150, 5000, 50.0),
            chain(0..150, 9000, 90.0),
        ];
        assert_eq!(mapq(&alignments, &chains, 150), 55);
    }

    #[test]
    fn repeat_fraction_scales_mapq() {
        let alignments = [alignment(0..150, 150, "150=", 1000)];
        let chains = [chain(0..150, 0, 150.0)];
        let mapq = bwa_mapq(&alignments, 0, &chains, 0, 150, &Scores::default(), 0.75);
        assert_eq!(mapq, 15);
    }
}
