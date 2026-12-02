use std::time::Instant;

use log::trace;

use crate::chain::Chain;
use crate::details::ChainDetails;
use crate::hit::{Hit, HitsDetails, find_hits};
use crate::index::{IndexEntry, StrobemerIndex};
use crate::mcsstrategy::McsStrategy;
use crate::refseq::{ContigStarts, REFERENCE_BITS};
use crate::seeding::QueryRandstrobe;

const N_PRECOMPUTED: usize = 1024;

/// Number of low bits used for the query start in an Anchor. The
/// remaining 44 bits hold the reference start.
const ANCHOR_QUERY_BITS: u32 = 64 - REFERENCE_BITS;
const ANCHOR_QUERY_MASK: u64 = (1 << ANCHOR_QUERY_BITS) - 1;
pub const MAXIMUM_QUERY_LENGTH: usize = 1 << ANCHOR_QUERY_BITS;

/// An anchor is represented by the start coordinate on the reference and
/// query (`ref_start` and `query_start`).
///
/// Anchors are packed into a single u64 so that sorting, deduplication and
/// chaining can use a single machine word.
/// `query_start` is packed into the lower `ANCHOR_QUERY_BITS` bits and
/// `ref_start` into the remaining upper bits so that sorting by the u64 value
/// implicitly sorts by (`ref_start`, `query_start`).
#[derive(Debug, Ord, PartialOrd, Eq, PartialEq, Clone, Copy)]
pub struct Anchor(u64);

impl Anchor {
    #[inline]
    pub fn new(ref_start: usize, query_start: usize) -> Self {
        debug_assert!(query_start < (1 << ANCHOR_QUERY_BITS));
        debug_assert!(ref_start < (1 << (64 - ANCHOR_QUERY_BITS)));
        Anchor(((ref_start as u64) << ANCHOR_QUERY_BITS) | query_start as u64)
    }

    #[inline]
    pub fn ref_start(self) -> usize {
        (self.0 >> ANCHOR_QUERY_BITS) as usize
    }

    #[inline]
    pub fn query_start(self) -> usize {
        (self.0 & ANCHOR_QUERY_MASK) as usize
    }
}

#[derive(Debug, Clone)]
pub struct ChainingParameters {
    pub max_lookback: usize,
    pub diag_diff_penalty: f32,
    pub gap_length_penalty: f32,
    pub valid_score_threshold: f32,
    pub min_chain_score: f32,
    pub max_ref_gap: Option<usize>,
    pub matches_weight: f32,
    pub max_diagonal_ratio: f32,
}

impl Default for ChainingParameters {
    fn default() -> Self {
        ChainingParameters {
            max_lookback: 50,
            diag_diff_penalty: 0.1,
            gap_length_penalty: 0.05,
            valid_score_threshold: 0.7,
            min_chain_score: 40.0,
            max_ref_gap: None,
            matches_weight: 0.01,
            max_diagonal_ratio: 10.0,
        }
    }
}

#[derive(Debug, Default)]
pub struct ChainingResult {
    best_score: f32,
    dp: Vec<f32>,
    predecessors: Vec<usize>,
    anchors: Vec<Anchor>,
    parameters: ChainingParameters,
}

#[derive(Debug)]
pub struct Chainer {
    k: usize,
    parameters: ChainingParameters,
    precomputed_scores: [f32; N_PRECOMPUTED],
}

impl Chainer {
    pub fn new(k: usize, parameters: ChainingParameters) -> Self {
        let mut precomputed_scores = [0f32; N_PRECOMPUTED];
        #[allow(clippy::needless_range_loop)]
        for i in 0..N_PRECOMPUTED {
            precomputed_scores[i] = compute_score(i, i, k, &parameters);
        }
        Chainer {
            k,
            parameters,
            precomputed_scores,
        }
    }

    fn compute_score_cached(&self, dq: usize, dr: usize) -> f32 {
        // dq == dr is usually the most common case
        if dq == dr && dq < N_PRECOMPUTED {
            self.precomputed_scores[dq]
        } else {
            compute_score(dq, dr, self.k, &self.parameters)
        }
    }

    // Inlining this into get_chains makes the DP loop slower
    #[inline(never)]
    fn collinear_chaining(
        &self,
        anchors: Vec<Anchor>,
        contig_starts: &ContigStarts,
        read_len: usize,
    ) -> ChainingResult {
        let n = anchors.len();
        if n == 0 {
            return ChainingResult::default();
        }

        // dynamic maximum lookback window based on read length
        let max_lookback = self.parameters.max_lookback.max(read_len / 200);
        // dynamic maximum allowed ref gap based on read length
        let max_ref_gap = self.parameters.max_ref_gap.unwrap_or(read_len);

        let mut dp = vec![self.k as f32; n];
        let mut predecessors = vec![usize::MAX; n];
        let mut best_score = 0.0;
        let mut best_index = usize::MAX;

        // Anchors are sorted by ref_start, so the contig index only moves forward
        let starts = &contig_starts.0;
        let mut contig_index = contig_starts.index(anchors[0].ref_start());
        for i in 0..n {
            let lookup_end = i.saturating_sub(max_lookback);
            let ai = anchors[i];

            // Flat start position of the contig that a[i] is on
            if ai.ref_start() >= starts[contig_index + 1] {
                contig_index +=
                    starts[contig_index + 1..].partition_point(|&x| x <= ai.ref_start());
            }
            let ref_contig_start = starts[contig_index];
            // Smallest ref_start of an anchor that is on the same contig as a[i]
            // and less than max_ref_gap away from it
            let min_ref_start =
                ref_contig_start.max((ai.ref_start() + 1).saturating_sub(max_ref_gap));
            for j in (lookup_end..i).rev() {
                let aj = anchors[j];

                // Do not attempt to chain to an anchor on a different contig or
                // too far away. This check works because we go through anchors
                // in reverse, so all remaining anchors are even further away.
                if aj.ref_start() < min_ref_start {
                    break;
                }

                let Some(dq) = ai.query_start().checked_sub(aj.query_start()) else {
                    // Not collinear
                    continue;
                };

                debug_assert!(
                    ai.ref_start() >= aj.ref_start(),
                    "anchors must be sorted by reference start position"
                );

                let dr = ai.ref_start() - aj.ref_start();

                if dq == dr {
                    // Same diagonal (the most common case): Avoid the division since the
                    // ratio is 1 (or NaN if dq == dr == 0, which never exceeds the maximum)
                    if dq > 0 && self.parameters.max_diagonal_ratio < 1.0 {
                        continue;
                    }
                } else {
                    let diagonal_ratio = dq.max(dr) as f32 / dq.min(dr) as f32;
                    if diagonal_ratio > self.parameters.max_diagonal_ratio {
                        continue;
                    }
                }

                // Skip the expensive score computation if it cannot improve dp[i]
                if dq != dr && dp[j] + score_upper_bound(dq, dr, self.k, &self.parameters) < dp[i] {
                    continue;
                }

                let score = self.compute_score_cached(dq, dr);
                let new_score = dp[j] + score;
                if new_score >= dp[i] {
                    dp[i] = new_score;
                    predecessors[i] = j;
                    // Runtime heuristic: If the predecessor is on the same diagonal,
                    // assume that it is the best one and skip the remaining ones.
                    if dq == dr {
                        break;
                    }
                }
            }

            // The above runtime heuristic sometimes skips the anchor that
            // represents the so-far optimal chain and can then give suboptimal
            // results. To mitigate the issue, we explicitly check that anchor.
            if best_index != usize::MAX {
                let aj = anchors[best_index];

                if aj.ref_start() >= min_ref_start && ai.query_start() > aj.query_start() {
                    let dq = ai.query_start() - aj.query_start();
                    let dr = ai.ref_start() - aj.ref_start();

                    let diagonal_ratio = dq.max(dr) as f32 / dq.min(dr) as f32;
                    if dr > 0 && diagonal_ratio <= self.parameters.max_diagonal_ratio {
                        let score = self.compute_score_cached(dq, dr);
                        let new_score = dp[best_index] + score;
                        if new_score > dp[i] {
                            dp[i] = new_score;
                            predecessors[i] = best_index;
                        }
                    }
                }
            }

            if dp[i] > best_score {
                best_score = dp[i];
                best_index = i;
            }
        }

        ChainingResult {
            best_score,
            dp,
            predecessors,
            anchors,
            parameters: self.parameters.clone(),
        }
    }

    pub fn get_chains(
        &self,
        query_randstrobes: &[Vec<QueryRandstrobe>; 2],
        index: &StrobemerIndex,
        rescue_distance: usize,
        mcs_strategy: McsStrategy,
        read_len: usize,
        supplementary: bool,
    ) -> (Vec<Chain>, ChainDetails, HitsDetails) {
        let hits_timer = Instant::now();

        let mut hits = [vec![], vec![]];
        let mut hits_details = [HitsDetails::default(), HitsDetails::default()];
        for is_revcomp in 0..2 {
            (hits[is_revcomp], hits_details[is_revcomp]) = find_hits(
                &query_randstrobes[is_revcomp],
                index,
                mcs_strategy,
                index.filter_cutoff(),
                rescue_distance,
            );
        }
        let mut time_find_hits = hits_timer.elapsed().as_secs_f64();

        // Runtime heuristic: If one orientation appears to have many more hits
        // than the other, we assume it is the correct one and do not check the
        // other.
        let mut orientations = vec![];
        if hits_details[0].is_better_than(&hits_details[1]) {
            orientations.push(0);
        } else if hits_details[1].is_better_than(&hits_details[0]) {
            orientations.push(1);
        } else {
            orientations.push(0);
            orientations.push(1);
        }

        let mut n_anchors = 0;
        let mut time_chaining = 0.0;
        let mut time_sort_anchors = 0.0;
        let mut chains = vec![];
        for &is_revcomp in &orientations {
            let hits_timer = Instant::now();
            let mut anchors = hits_to_anchors(&hits[is_revcomp], index);
            time_find_hits += hits_timer.elapsed().as_secs_f64();

            let timer = Instant::now();
            n_anchors += anchors.len();
            trace!("Chaining {} anchors", anchors.len());
            debug_assert!(
                read_len < (1 << ANCHOR_QUERY_BITS),
                "query positions must fit in ANCHOR_QUERY_BITS bits"
            );
            anchors.sort_unstable();
            anchors.dedup();
            time_sort_anchors += timer.elapsed().as_secs_f64();

            // trace!(
            //     "Anchors for {} strand [{}]",
            //     if is_revcomp == 0 {
            //         "forward"
            //     } else {
            //         "reverse"
            //     },
            //     anchors
            //         .iter()
            //         .map(|anchor| format!("{:?}", anchor))
            //         .collect::<Vec<_>>()
            //         .join(",")
            // );

            let chaining_timer = Instant::now();
            let chaining_result = self.collinear_chaining(anchors, &index.contig_starts, read_len);

            chaining_result.extract_chains(
                index.k(),
                is_revcomp == 1,
                &index.contig_starts,
                supplementary,
                &mut chains,
            );
            time_chaining += chaining_timer.elapsed().as_secs_f64();
        }
        let mut hits_details12 = hits_details[0].clone();
        hits_details12 += hits_details[1].clone();
        let details = ChainDetails {
            n_reads: 1,
            n_randstrobes: query_randstrobes[0].len() + query_randstrobes[1].len(),
            n_anchors,
            n_chains: chains.len(),
            time_randstrobes: 0.0,
            time_find_hits,
            time_sort_anchors,
            time_chaining,
            time_sort_chains: 0.0,
        };

        (chains, details, hits_details12)
    }
}

/// Returns the chaining score between two anchors based on their distance.
///
/// This function calculates the score contribution when chaining two anchors,
/// considering their relative positions on the query and reference sequences.
/// It penalizes large gaps and diagonal differences to encourage collinear chains.
///
/// # Parameters
///
/// - `dq`: Difference in query start positions between anchor i and anchor j
///   (i.e., ai.query_start - aj.query_start). Must be > 0.
/// - `dr`: Difference in reference start positions between anchor i and anchor j
///   (i.e., ai.ref_start - aj.ref_start). Must be > 0.
/// - `k`: Length of the k-mer used to form the anchor.
/// - `chaining_params`: Parameters controlling penalties:
///   - `diag_diff_penalty`: Multiplier for the absolute difference |dr - dq|, penalizing non-diagonal moves.
///   - `gap_length_penalty`: Multiplier for min(dq, dr), penalizing longer gaps.
fn compute_score(dq: usize, dr: usize, k: usize, parameters: &ChainingParameters) -> f32 {
    let dd = dr.abs_diff(dq);
    let dg = dq.min(dr);
    let mut score = k.min(dg) as f32;
    let dg = dg.saturating_sub(k);

    let lin_penalty =
        parameters.diag_diff_penalty * dd as f32 + parameters.gap_length_penalty * dg as f32;
    let log_penalty = if dd >= 1 {
        (dd as f32 + 1f32).log2()
    } else {
        0.0
    };
    score -= lin_penalty + 0.5 * log_penalty;

    score
}

/// compute_score without the (non-negative) log penalty, which makes it an
/// upper bound. Must use the same operations as compute_score.
fn score_upper_bound(dq: usize, dr: usize, k: usize, parameters: &ChainingParameters) -> f32 {
    let dd = dr.abs_diff(dq);
    let dg = dq.min(dr);
    let score = k.min(dg) as f32;
    let dg = dg.saturating_sub(k);
    score - (parameters.diag_diff_penalty * dd as f32 + parameters.gap_length_penalty * dg as f32)
}

fn add_to_anchors_full(
    anchors: &mut Vec<Anchor>,
    query_start: usize,
    query_end: usize,
    index: &StrobemerIndex,
    entry: IndexEntry,
) {
    let mut min_length_diff = usize::MAX;
    let forward_hash = entry.hash();
    for i in entry.position..index.len() {
        let entry = index.entry(i);
        if entry.hash() != forward_hash {
            break;
        }
        let ref_start = entry.ref_start();
        let ref_end = ref_start + entry.strobe2_offset() + index.k();
        let length_diff = (query_end - query_start).abs_diff(ref_end - ref_start);
        if length_diff <= min_length_diff {
            anchors.push(Anchor::new(ref_start, query_start));
            // For a short randstrobe (max_seed_length == k) both strobes coincide;
            // avoid adding a second, identical anchor. This matters in aDNA mode.
            if ref_start != ref_end - index.k() {
                anchors.push(Anchor::new(ref_end - index.k(), query_end - index.k()));
            }
            min_length_diff = length_diff;
        }
    }
}

fn add_to_anchors_partial(
    anchors: &mut Vec<Anchor>,
    query_start: usize,
    index: &StrobemerIndex,
    entry: IndexEntry,
) {
    let forward_hash = entry.get_hash_partial_forward();
    for i in entry.position..index.len() {
        let entry = index.entry(i);
        // Filter out partial lookups with different orientation
        if entry.get_hash_partial_forward() != forward_hash {
            break;
        }

        anchors.push(Anchor::new(entry.ref_start(), query_start));
    }
}

fn hits_to_anchors(hits: &Vec<Hit>, index: &StrobemerIndex) -> Vec<Anchor> {
    let mut anchors = vec![];
    for hit in hits {
        if hit.is_filtered {
            continue;
        }
        if hit.is_partial {
            if let Some(forward_entry) = index.get_partial_forward_from(hit.hash, hit.position) {
                add_to_anchors_partial(&mut anchors, hit.query_start, index, forward_entry);
            }
        } else {
            add_to_anchors_full(
                &mut anchors,
                hit.query_start,
                hit.query_end,
                index,
                index.entry(hit.position),
            );
        }
    }

    anchors
}

/// A part of the query covered by chains, with the best chain score
struct QueryInterval {
    start: usize,
    end: usize,
    best_score: f32,
}

/// Decides whether a chain covering `start..end` on the query is kept, and
/// records it in `intervals`.
///
/// The chain belongs to the first interval that overlaps it by at least half
/// of the shorter of the two spans. If there is none, a new interval is added
/// for the chain and the chain is kept.
///
/// Within its interval, a chain scoring higher than the interval's best is
/// kept, and the interval takes over the chain's span and score. Otherwise the
/// chain is rejected if it scores below `valid_score_threshold` times the
/// interval's best.
///
/// Returns whether the chain is kept.
fn admit_chain(
    intervals: &mut Vec<QueryInterval>,
    start: usize,
    end: usize,
    score: f32,
    parameters: &ChainingParameters,
) -> bool {
    for interval in intervals.iter_mut() {
        let overlap = interval
            .end
            .min(end)
            .saturating_sub(interval.start.max(start));
        if overlap * 2 < (end - start).min(interval.end - interval.start) {
            continue;
        }

        if score > interval.best_score {
            interval.start = start;
            interval.end = end;
            interval.best_score = score;
        } else if score < interval.best_score * parameters.valid_score_threshold {
            return false;
        }

        return true;
    }

    intervals.push(QueryInterval {
        start,
        end,
        best_score: score,
    });

    true
}

impl ChainingResult {
    /// Extract chains scoring at least `valid_score_threshold` times the best
    /// chain. With `supplementary`, also extract chains scoring at least
    /// `min_chain_score` and chains cut where they share a parent with a better
    /// chain, both marked as supplementary.
    fn extract_chains(
        &self,
        k: usize,
        is_revcomp: bool,
        contig_starts: &ContigStarts,
        supplementary: bool,
        chains: &mut Vec<Chain>,
    ) {
        let n = self.anchors.len();
        let primary_score = self.best_score * self.parameters.valid_score_threshold;
        let valid_score = if supplementary {
            primary_score.min(self.parameters.min_chain_score)
        } else {
            primary_score
        };

        // Track anchors whose successor scores higher to drop them from the
        // candidate list before sorting.
        let mut has_better_successor = vec![];
        if supplementary {
            has_better_successor = vec![false; n];
            for j in 0..n {
                let i = self.predecessors[j];
                if i != usize::MAX && self.dp[j] > self.dp[i] {
                    has_better_successor[i] = true;
                }
            }
        }

        let mut candidates = vec![];
        for (i, &score) in self.dp.iter().enumerate() {
            if score >= valid_score && !(supplementary && has_better_successor[i]) {
                candidates.push((i, score));
            }
        }

        candidates.sort_by(|a, b| b.1.total_cmp(&a.1));

        let mut used = vec![false; n];
        let mut intervals = Vec::new();
        for (i, mut score) in candidates {
            if used[i] {
                continue;
            }
            used[i] = true;

            let mut j = i;
            let mut overlaps = false;
            let mut n_chain_anchors = 1;

            let mut matching_bases = k;
            let mut ref_coverage = self.anchors[i].ref_start();

            while self.predecessors[j] != usize::MAX {
                let predecessor = self.predecessors[j];
                if used[predecessor] {
                    overlaps = true;
                    break;
                }
                j = predecessor;
                n_chain_anchors += 1;
                used[j] = true;

                matching_bases += ref_coverage
                    .saturating_sub(self.anchors[j].ref_start())
                    .min(k);
                ref_coverage = self.anchors[j].ref_start();
            }

            // A chain sharing a parent with a better chain is cut to the part
            // that is not shared. It is only useful for the supplementary search.
            if overlaps {
                if !supplementary {
                    continue;
                }
                score = self.dp[i] - self.dp[j] + k as f32;
                if score < valid_score {
                    continue;
                }
            }

            let first = &self.anchors[j];
            let last = &self.anchors[i];
            let query_start = first.query_start();
            let query_end = last.query_start() + k;
            if !admit_chain(
                &mut intervals,
                query_start,
                query_end,
                score,
                &self.parameters,
            ) {
                continue;
            }

            // Walk the chain again to collect its anchors (from last to first)
            // into a Vec of exact size
            let mut chain_anchors = Vec::with_capacity(n_chain_anchors);
            let mut current = i;
            for _ in 0..n_chain_anchors {
                chain_anchors.push(self.anchors[current]);
                current = self.predecessors[current];
            }

            chains.push(Chain {
                id: chains.len(),
                query_start,
                query_end,
                ref_contig_start: contig_starts.ref_contig_start(first.ref_start()),
                ref_start: first.ref_start(),
                ref_end: last.ref_start() + k,
                matching_bases,
                score: score + chain_anchors.len() as f32 * self.parameters.matches_weight,
                is_revcomp,
                is_supplementary: overlaps || score < primary_score,
                anchors: chain_anchors,
            });
        }
    }
}

#[cfg(test)]
pub mod test {
    use crate::{
        chainer::{Anchor, MAXIMUM_QUERY_LENGTH},
        refseq::{ContigStarts, MAXIMUM_REFERENCE_LENGTH},
    };

    use super::{Chainer, ChainingParameters};

    /// A Vec of Anchors
    #[macro_export]
    macro_rules! anchors {
        ( $( ($ref_start:expr, $query_start:expr) ),* $(,)?) => {
            {
                vec![
                    $( $crate::chainer::Anchor::new($ref_start, $query_start), )*
                ]
            }
        };
    }

    #[test]
    fn anchor_packing() {
        for (ref_start, query_start) in [
            (3_100_000_000, 99_999),
            (5, 7),
            (5, 2),
            (0, (1 << 20) - 1),
            (1, 0),
            (MAXIMUM_REFERENCE_LENGTH - 1, MAXIMUM_QUERY_LENGTH - 1),
        ] {
            let anchor = Anchor::new(ref_start, query_start);
            assert_eq!(anchor.ref_start(), ref_start);
            assert_eq!(anchor.query_start(), query_start);
        }
    }

    #[test]
    fn chainer_early_break() {
        let chainer = Chainer::new(20, ChainingParameters::default());
        #[rustfmt::skip]
        let anchors = anchors![
            (0, 0),
            (30, 20),
            (60, 0),
            (95, 35),
        ];
        let starts = ContigStarts::new(vec![0], 200);
        let chaining_result = chainer.collinear_chaining(anchors.clone(), &starts, 2000);

        // The best chain has score 42.342842 and uses anchors 0, 1, 3.
        // When using the heuristic that breaks early if the predecessor is on the
        // same diagonal, a suboptimal chain is found that has score 38.2 and
        // consists of anchors 2 and 3.
        assert!(chaining_result.best_score > 42.0);

        // Anchors 1 and 3 are 65 apart on the reference, just within max_ref_gap
        let parameters = ChainingParameters {
            max_ref_gap: Some(66),
            ..ChainingParameters::default()
        };
        let chainer = Chainer::new(20, parameters);
        let chaining_result = chainer.collinear_chaining(anchors, &starts, 2000);
        assert!(chaining_result.best_score > 42.0);
    }

    #[test]
    fn recover_lower_scoring_sub_chain_for_supplementary() {
        let chainer = Chainer::new(20, ChainingParameters::default());
        let starts = ContigStarts::new(vec![0], 100_000);
        let extract = |anchors| {
            let mut chains = vec![];
            chainer
                .collinear_chaining(anchors, &starts, 2000)
                .extract_chains(20, false, &starts, true, &mut chains);
            chains
        };

        #[rustfmt::skip]
        let chains = extract(anchors![
            (0, 0), (20, 20), (40, 40), (60, 60), (80, 80), (100, 100),
            (1090, 200), (1110, 220), (1130, 240),
        ]);
        let alone = extract(anchors![(1090, 200), (1110, 220), (1130, 240)]);

        assert_eq!(chains.len(), 2);
        assert_eq!(alone.len(), 1);
        let (cut, whole) = (&chains[1], &alone[0]);
        assert_eq!(cut.anchors, whole.anchors);
        assert_eq!(
            (
                cut.query_start,
                cut.query_end,
                cut.ref_start,
                cut.ref_end,
                cut.matching_bases
            ),
            (
                whole.query_start,
                whole.query_end,
                whole.ref_start,
                whole.ref_end,
                whole.matching_bases
            ),
        );

        assert!((cut.score - whole.score).abs() < 1e-4);
    }

    #[test]
    fn low_scoring_chains_are_supplementary() {
        let chainer = Chainer::new(20, ChainingParameters::default());
        let starts = ContigStarts::new(vec![0], 100_000);
        let extract = |supplementary| {
            let mut chains = vec![];
            #[rustfmt::skip]
            let anchors = anchors![
                (0, 0), (20, 20), (40, 40), (60, 60), (80, 80), (100, 100),
                (1090, 200), (1110, 220), (1130, 240),
            ];
            chainer
                .collinear_chaining(anchors, &starts, 2000)
                .extract_chains(20, false, &starts, supplementary, &mut chains);
            chains
        };

        let chains = extract(true);
        assert_eq!(chains.len(), 2);
        assert!(!chains[0].is_supplementary);
        assert!(chains[1].is_supplementary);

        let chains = extract(false);
        assert_eq!(chains.len(), 1);
        assert!(!chains[0].is_supplementary);
    }

    #[test]
    fn linear_score_adjacent_anchors() {
        let chainer = Chainer::new(20, ChainingParameters::default());
        #[rustfmt::skip]
        let anchors = anchors![
            (0,0),
            (20,20),
            (40, 40),
        ];
        let starts = ContigStarts::new(vec![0], 200);
        let chaining_result = chainer.collinear_chaining(anchors[0..1].to_vec(), &starts, 200);
        let score1 = chaining_result.best_score;
        assert_eq!(
            chainer
                .collinear_chaining(anchors[0..2].to_vec(), &starts, 200)
                .best_score,
            score1 * 2.0
        );
        assert_eq!(
            chainer
                .collinear_chaining(anchors[0..3].to_vec(), &starts, 200)
                .best_score,
            score1 * 3.0
        );
    }

    #[test]
    fn diagonal_ratio_exceeded() {
        let chainer = Chainer::new(20, ChainingParameters::default());
        #[rustfmt::skip]
        let anchors = anchors![
            (0,0), (11,1)
        ];
        let starts = ContigStarts::new(vec![0], 200);
        let chaining_result = chainer.collinear_chaining(anchors, &starts, 2000);
        // dr=11, dq=1 gives a diagonal ratio of 11.0, exceeding the default max of 10.
        // The two anchors cannot be chained, so the best score is that of a single anchor.
        assert_eq!(chaining_result.best_score, chainer.k as f32);
    }
}
