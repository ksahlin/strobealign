//! BWA-MEM/minibwa-style mapping quality for single-end reads
//!
//! This follows the short-read MAPQ of minibwa (`mb_set_mapq`), which in turn
//! follows BWA-MEM (`mem_approx_mapq_se`):
//!
//! ```text
//! Δ             = (dp_max − dp_max2) / a
//! id            = mlen / blen
//! length_factor = (c · id²)²,  c = 1 if blen < 50 else log(50) / log(blen)
//! MAPQ          = 10·log10(4) · Δ · length_factor − 10·log10(n_sub + 1)
//! ```
//!
//! clamped to [0, 60]. Differences to minibwa:
//! - c uses log(50) as intended; BWA-MEM and minibwa use 3 = ⌊ln 50⌋
//!   because of an integer truncation.
//! - dp_max charges the same gap cost as the aligner (open + (k − 1)·extend
//!   for a k bp gap); minibwa charges one fixed cost per gap.
//! - Rounding happens once, at the end, and there is no "MAPQ ≥ 1 if the
//!   best hit is strictly better" floor.
//!
//! Two additions, both always on:
//! - Chain competitor: chains that were not extended also count as
//!   competitors, with an estimated score dp_max · subsc / score0 (subsc:
//!   competing chain score, score0: chain score of the primary). Strobealign
//!   extends few chains, so the aligned competitors alone are often too weak.
//! - Repeat scale: the MAPQ is multiplied by (1 − fraction of seed lookups
//!   filtered as repetitive), like BWA-MEM's `frac_rep`. In high-copy repeats
//!   the equally good copies are often never found, because their seeds were
//!   filtered.
//!
//! When there is no competitor at all (aligned or chain), minibwa's fallback
//! (minimap2's formula) is used, based on chain scores.

use std::fmt::{Display, Formatter};

use crate::aligner::Scores;
use crate::cigar::{Cigar, CigarOperation, OpLen};

/// Which formula is used for the mapping quality of single-end reads
#[derive(Default, Debug, PartialEq, Eq, Copy, Clone, clap::ValueEnum)]
pub enum MapqModel {
    /// strobealign's own: 60 · (S1 − S2) / S1
    #[default]
    Strobealign,

    /// BWA-MEM/minibwa-style Phred-scaled score gap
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
/// Two hits compete if they overlap on the query by at least this fraction
/// of the shorter query span (BWA-MEM/minibwa `mask_level`)
const MASK_LEVEL: f64 = 0.5;
/// Alignments shorter than this get length factor 1 (`mapQ_coef_len`)
const COEF_LEN: f64 = 50.0;
/// Fraction of the read a chain must cover to be fully trusted in the
/// fallback formula (minibwa `pen_chn`)
const MIN_CHAIN_COVERAGE: f64 = 0.1;
/// minimap2's MAPQ coefficient, 40 per natural-log unit of score
const CHAIN_COEF: f64 = 40.0;

/// What the mapping quality needs to know about one alignment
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
    fn identity(&self) -> f64 {
        if self.blen == 0 {
            0.0
        } else {
            self.mlen as f64 / self.blen as f64
        }
    }

    fn is_same_alignment(&self, other: &AlignmentSummary) -> bool {
        self.contig_id == other.contig_id
            && self.contig_start == other.contig_start
            && self.ref_span == other.ref_span
            && self.is_revcomp == other.is_revcomp
            && self.query_start == other.query_start
            && self.query_end == other.query_end
    }
}

/// Query and reference interval and score of a chain
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ChainSummary {
    pub query_start: usize,
    pub query_end: usize,
    /// Reference interval (flat coordinates), used to recognize chains that
    /// lie at the primary alignment's locus
    pub ref_start: usize,
    pub ref_end: usize,
    pub is_revcomp: bool,
    pub score: f32,
}

impl ChainSummary {
    fn overlaps_on_reference(&self, other: &ChainSummary) -> bool {
        self.is_revcomp == other.is_revcomp
            && self.ref_start < other.ref_end
            && other.ref_start < self.ref_end
    }
}

/// Highest running score along the alignment, starting at 0 and reset to 0
/// whenever it becomes negative (as minibwa's `dp_max`, but with the
/// aligner's gap cost)
pub fn dp_max(cigar: &Cigar, scores: &Scores) -> i32 {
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

/// Number of matching columns and of all alignment columns (=, X, I, D)
pub fn match_and_block_length(cigar: &Cigar) -> (usize, usize) {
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

/// Whether two query intervals overlap by at least MASK_LEVEL of the shorter one
fn overlaps(start1: usize, end1: usize, start2: usize, end2: usize) -> bool {
    let overlap = end1.min(end2).saturating_sub(start1.max(start2));
    let shorter = (end1 - start1).min(end2 - start2);
    overlap > 0 && overlap as f64 >= MASK_LEVEL * shorter as f64
}

/// Phred value of a score gap Δ (in match units): 10·log10(4) per unit
pub fn gap_mapq(delta: f64) -> f64 {
    10.0 * 4f64.log10() * delta
}

/// (c · id²)², c = 1 if blen < 50 else log(50)/log(blen)
pub fn length_factor(blen: usize, identity: f64) -> f64 {
    let blen = blen as f64;
    let c = if blen < COEF_LEN {
        1.0
    } else {
        COEF_LEN.log10() / blen.log10()
    };
    let x = c * identity * identity;
    x * x
}

/// 10·log10(n_sub + 1)
pub fn near_best_penalty(n_sub: usize) -> f64 {
    10.0 * ((n_sub + 1) as f64).log10()
}

/// Mapping quality of `alignments[primary]`, computed from all alignments
/// made for the read and all chains (including those that were not extended).
///
/// `primary_chain` is the index (in `chains`) of the chain extended into the
/// primary alignment; it is excluded when looking for competing chains.
/// `repeat_fraction` is the fraction of the read's seed lookups that were
/// filtered as repetitive.
pub fn bwa_mapq(
    alignments: &[AlignmentSummary],
    primary: usize,
    chains: &[ChainSummary],
    primary_chain: Option<usize>,
    read_len: usize,
    scores: &Scores,
    min_chain_score: f32,
    repeat_fraction: f64,
) -> u8 {
    let best = &alignments[primary];
    let a = scores.match_ as f64;
    let sub_diff = (scores.match_ as i32 + scores.mismatch as i32).max(scores.gap_open as i32);

    let mut dp_max2: Option<i32> = None;
    let mut n_sub = 0;
    for (i, other) in alignments.iter().enumerate() {
        if i == primary
            || best.is_same_alignment(other)
            || !overlaps(
                best.query_start,
                best.query_end,
                other.query_start,
                other.query_end,
            )
        {
            continue;
        }
        dp_max2 = Some(dp_max2.map_or(other.dp_max, |s| s.max(other.dp_max)));
        if best.dp_max - other.dp_max <= sub_diff {
            n_sub += 1;
        }
    }

    // Best chain overlapping the primary chain on the query, but lying
    // elsewhere on the reference
    let primary_chain_summary = primary_chain.map(|i| chains[i]);
    let mut best_other_chain: Option<f32> = None;
    for (i, chain) in chains.iter().enumerate() {
        if Some(i) == primary_chain
            || primary_chain_summary.is_some_and(|p| p.overlaps_on_reference(chain))
            || !overlaps(
                best.chain_query_start,
                best.chain_query_end,
                chain.query_start,
                chain.query_end,
            )
        {
            continue;
        }
        best_other_chain = Some(best_other_chain.map_or(chain.score, |s| s.max(chain.score)));
    }
    let score0 = best.chain_score as f64;

    // A competing chain that was not extended: estimate its alignment score
    if score0 > 0.0 {
        if let Some(subsc) = best_other_chain {
            let estimate = (best.dp_max as f64 * (subsc as f64 / score0).min(1.0)).round() as i32;
            dp_max2 = Some(dp_max2.map_or(estimate, |s| s.max(estimate)));
        }
    }

    let identity = best.identity();
    let mapq = match dp_max2 {
        Some(dp_max2) if dp_max2 > 0 && best.dp_max > 0 => {
            let delta = (best.dp_max - dp_max2).max(0) as f64 / a;
            gap_mapq(delta) * length_factor(best.blen, identity)
        }
        _ => {
            // No competitor: minimap2's formula on chain scores
            let subsc = min_chain_score;
            if score0 <= 0.0 || best.dp_max <= 0 {
                0.0
            } else {
                let coverage_scale = (score0 / (MIN_CHAIN_COVERAGE * read_len as f64)).min(1.0);
                let ratio = (subsc as f64 / score0).min(1.0);
                CHAIN_COEF
                    * coverage_scale
                    * identity
                    * (1.0 - ratio)
                    * (best.dp_max as f64 / a).ln()
            }
        }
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
        // 40 bp read, 3 bp clipped: 10 matches, mismatch, 8 matches,
        // 1 bp insertion, 6 matches, 1 bp deletion, 11 matches
        let cigar = Cigar::from_str("10=1X8=1I6=1D11=").unwrap();
        let scores = Scores::default();
        // 20, 12, 28, 16 (gap 12), 28, 16, 38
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
        // 40 − (12 + 4) + 40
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
        // primary: dp_max 38, mlen 35, blen 38; competitor dp_max 22
        // 6.0206 · (38 − 22)/2 · (35/38)^4 = 34.66
        let alignments = vec![summary(3, 40, 38, 35, 38), summary(3, 40, 22, 30, 38)];
        let mapq = bwa_mapq(&alignments, 0, &[], None, 40, &Scores::default(), 40.0, 0.0);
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
            bwa_mapq(&other, 0, &[], None, 150, &Scores::default(), 40.0, 0.0),
            0
        );
    }

    #[test]
    fn one_mismatch_gap_at_150bp() {
        // gap 10 score units = 5 match units: 30.1 · 0.6096 = 18.35, minus
        // near_best_penalty(1) = 3.01 → 15
        let mut alignments = vec![
            summary(0, 150, 300, 150, 150),
            summary(0, 150, 290, 149, 150),
        ];
        alignments[1].contig_start += 5000;
        assert_eq!(
            bwa_mapq(
                &alignments,
                0,
                &[],
                None,
                150,
                &Scores::default(),
                40.0,
                0.0
            ),
            15
        );
    }

    #[test]
    fn identical_alignment_is_not_a_competitor() {
        let alignments = vec![
            summary(0, 150, 300, 150, 150),
            summary(0, 150, 300, 150, 150),
        ];
        // No aligned competitor, no other chain → fallback with subsc = 40
        let mapq = bwa_mapq(
            &alignments,
            0,
            &[],
            None,
            150,
            &Scores::default(),
            40.0,
            0.0,
        );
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
            40.0,
            0.0,
        );
        // fallback: 40 · 1 · 1 · (1 − 40/100) · ln(100) = 110.5 → 60
        assert_eq!(mapq, 60);
    }

    #[test]
    fn competing_chain_without_alignment() {
        let alignments = vec![summary(0, 150, 300, 150, 150)];
        let chains = [chain(0, 150, 150.0, 0), chain(0, 150, 147.0, 1000)];
        // estimate 300 · 147/150 = 294: Δ = 3 → 18.06 · 0.6096 = 11.01
        let mapq = bwa_mapq(
            &alignments,
            0,
            &chains,
            Some(0),
            150,
            &Scores::default(),
            40.0,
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
        // Δ = 25: 150.5 · 0.6096 → 60 before the penalty; 3 hits are > 12 below → n_sub = 0
        assert_eq!(
            bwa_mapq(
                &alignments,
                0,
                &[],
                None,
                150,
                &Scores::default(),
                40.0,
                0.0
            ),
            60
        );
        for s in alignments.iter_mut().skip(1) {
            s.dp_max = 290;
        }
        // Δ = 5: 30.1 · 0.6096 = 18.35 − 10·log10(4) = 12.33
        assert_eq!(
            bwa_mapq(
                &alignments,
                0,
                &[],
                None,
                150,
                &Scores::default(),
                40.0,
                0.0
            ),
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
            40.0,
            0.0,
        );
        assert_eq!(mapq, 60);
    }

    #[test]
    fn chain_competitor_estimates_dp_max2() {
        // aligned competitor far below; unextended chain at 0.9 of score0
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
        // aligned competitor alone would give 60; estimate 270: Δ = 15 →
        // 90.3 · 0.6096 = 55.05
        let mapq = bwa_mapq(
            &alignments,
            0,
            &chains,
            Some(0),
            150,
            &Scores::default(),
            40.0,
            0.0,
        );
        assert_eq!(mapq, 55);
    }

    #[test]
    fn repeat_fraction_scales_mapq() {
        let alignments = vec![summary(0, 150, 300, 150, 150)];
        assert_eq!(
            bwa_mapq(
                &alignments,
                0,
                &[],
                None,
                150,
                &Scores::default(),
                40.0,
                0.75
            ),
            15
        );
    }
}
