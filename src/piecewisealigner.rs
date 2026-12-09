use crate::{
    aligner::{AlignmentInfo, Scores, hamming_align_global},
    chainer::Anchor,
    cigar::CigarOperation,
    simdaligner::{AlignmentResult, SimdAligner, SplitReferenceAlignment},
};
use std::cell::RefCell;

pub struct PiecewiseAligner {
    scores: Scores,
    k: usize,
    bandwidth: usize,
    max_extension: usize,
    score_drop: u32,
    simd_aligner: RefCell<SimdAligner>,
}

impl Clone for PiecewiseAligner {
    fn clone(&self) -> Self {
        PiecewiseAligner::new(
            self.scores,
            self.k,
            self.bandwidth,
            self.max_extension,
            self.score_drop,
        )
    }
}

impl PiecewiseAligner {
    pub fn new(
        scores: Scores,
        k: usize,
        bandwidth: usize,
        max_extension: usize,
        score_drop: u32,
    ) -> Self {
        PiecewiseAligner {
            scores,
            k,
            bandwidth,
            max_extension,
            score_drop,
            simd_aligner: RefCell::new(SimdAligner::new(scores)),
        }
    }

    /// Aligns the query sequence region before the first anchor.
    ///
    /// This method handles the prefix alignment by taking the query sequence up to the
    /// first anchor's start position and aligning it against a corresponding region in
    /// the reference sequence. The reference region is extended backward from the anchor
    /// by the query prefix length plus padding to allow for potential indels.
    ///
    /// # Parameters
    ///
    /// * `query` - The full query sequence as a byte slice
    /// * `refseq` - The full reference sequence as a byte slice
    /// * `first_anchor` - The first anchor
    /// * `padding` - Additional bases to include in the reference region to account for
    ///   potential insertions/deletions
    ///
    /// # Returns
    ///
    /// An [`AlignmentResult`] containing:
    /// - The alignment score (including end bonus if alignment starts at the beginning of
    ///   the query)
    /// - Start and end positions in both sequences
    /// - A CIGAR string representing the alignment operations
    ///
    /// If there is no sequence before the first anchor or the alignment score is 0,
    /// returns a result indicating the alignment starts at the first anchor position.
    fn align_before_first_anchor(
        &self,
        query: &[u8],
        refseq: &[u8],
        first_anchor: &Anchor,
        padding: usize,
    ) -> AlignmentResult {
        if first_anchor.query_start() > 0 && first_anchor.ref_start() > 0 {
            let query_from = if self.max_extension > 0 {
                first_anchor
                    .query_start()
                    .saturating_sub(self.max_extension)
            } else {
                0
            };
            let query_part = &query[query_from..first_anchor.query_start()];
            let ref_start = first_anchor
                .ref_start()
                .saturating_sub(query_part.len() + padding);
            let ref_part = &refseq[ref_start..first_anchor.ref_start()];

            let mut pre_align = self.simd_aligner.borrow_mut().local_start_alignment(
                query_part,
                ref_part,
                Some(self.bandwidth),
                query_from == 0,
                Some(self.score_drop),
            );

            if pre_align.score == 0 {
                AlignmentResult {
                    query_start: first_anchor.query_start(),
                    ref_start: first_anchor.ref_start(),
                    ..Default::default()
                }
            } else {
                pre_align.ref_start += ref_start;
                pre_align.query_start += query_from;
                pre_align
            }
        } else {
            AlignmentResult {
                query_start: first_anchor.query_start(),
                ref_start: first_anchor.ref_start(),
                score: if first_anchor.query_start() == 0 {
                    self.scores.end_bonus as i32
                } else {
                    0
                },
                ..Default::default()
            }
        }
    }

    /// Aligns the query sequence region after the last anchor.
    ///
    /// This method handles the suffix alignment by taking the query sequence after the
    /// last anchor's end position and aligning it against a corresponding region in
    /// the reference sequence. The reference region is extended forward from the anchor
    /// by the query suffix length plus padding to allow for potential indels.
    ///
    /// # Parameters
    ///
    /// * `query` - The full query sequence as a byte slice
    /// * `refseq` - The full reference sequence as a byte slice
    /// * `last_anchor` - The last anchor
    /// * `padding` - Additional bases to include in the reference region to account for
    ///   potential insertions/deletions
    ///
    /// # Returns
    ///
    /// An [`AlignmentResult`] containing:
    /// - The alignment score (including end bonus if alignment reaches the end of the query)
    /// - Start and end positions in both sequences
    /// - A CIGAR string representing the alignment operations
    ///
    /// If there is no sequence after the last anchor or the alignment score is 0,
    /// returns a result indicating the alignment ends at the last anchor position.
    fn align_after_last_anchor(
        &self,
        query: &[u8],
        refseq: &[u8],
        last_anchor: &Anchor,
        padding: usize,
    ) -> AlignmentResult {
        let last_anchor_query_end = last_anchor.query_start() + self.k;
        let last_anchor_ref_end = last_anchor.ref_start() + self.k;

        if last_anchor_query_end < query.len() && last_anchor_ref_end < refseq.len() {
            let query_to = if self.max_extension > 0 {
                query.len().min(last_anchor_query_end + self.max_extension)
            } else {
                query.len()
            };
            let query_part = &query[last_anchor_query_end..query_to];
            let ref_end = refseq
                .len()
                .min(last_anchor_ref_end + query_part.len() + padding);
            let ref_part = &refseq[last_anchor_ref_end..ref_end];

            let mut post_align = self.simd_aligner.borrow_mut().local_end_alignment(
                query_part,
                ref_part,
                Some(self.bandwidth),
                query_to == query.len(),
                Some(self.score_drop),
            );

            if post_align.score == 0 {
                AlignmentResult {
                    query_end: last_anchor_query_end,
                    ref_end: last_anchor_ref_end,
                    ..Default::default()
                }
            } else {
                post_align.query_end += last_anchor_query_end;
                post_align.ref_end += last_anchor_ref_end;
                post_align
            }
        } else {
            AlignmentResult {
                query_end: last_anchor_query_end,
                ref_end: last_anchor_ref_end,
                score: if last_anchor_query_end == query.len() {
                    self.scores.end_bonus as i32
                } else {
                    0
                },
                ..Default::default()
            }
        }
    }

    /// Performs piecewise alignment between query and reference sequences using anchor.
    ///
    /// This method implements a piecewise alignment extension strategy that uses previously
    /// calculated anchors from chaining (exact k-mer matches) to guide the alignment.
    /// The alignment is constructed by:
    /// -  Aligning the sequence before the first anchor
    /// -  Adding each anchor as a perfect match of length k
    /// -  Aligning regions between consecutive anchors
    /// -  Aligning the sequence after the last anchor
    ///
    /// Between anchors, the method uses different strategies based on the distance:
    /// - If both sequences have positive gaps of equal length, attempts Hamming distance
    ///   alignment first (faster), falling back to full global alignment if quality is poor
    /// - If gaps are unequal or negative (overlapping anchors), handles insertions/deletions
    ///   directly without alignment
    ///
    /// # Parameters
    ///
    /// * `query` - The query sequence as a byte slice
    /// * `refseq` - The reference sequence as a byte slice
    /// * `anchors` - A slice of anchor sorted from last to first (reverse order)
    /// * `padding` - Additional bases to include when aligning prefix/suffix regions to
    ///   account for potential insertions/deletions
    ///
    /// # Returns
    ///
    /// An [`Option<AlignmentInfo>`] containing:
    /// - `Some(AlignmentInfo)` with the alignment score, CIGAR string, edit distance,
    ///   and start/end positions in both sequences if the alignment score is positive
    /// - `None` if the alignment score is <= 0
    pub fn extend_piecewise(
        &self,
        query: &[u8],
        refseq: &[u8],
        anchors: &[Anchor],
        padding: usize,
    ) -> Option<AlignmentInfo> {
        let AlignmentResult {
            mut cigar,
            ref_start,
            query_start,
            mut score,
            ..
        } = self.align_before_first_anchor(query, refseq, anchors.last()?, padding);

        score += self.k as i32 * self.scores.match_ as i32;
        cigar.push(CigarOperation::Eq, self.k);

        for i in (1..anchors.len()).rev() {
            let curr_query_start = anchors[i - 1].query_start();
            let curr_ref_start = anchors[i - 1].ref_start();
            let prev_query_end = anchors[i].query_start() + self.k;
            let prev_ref_end = anchors[i].ref_start() + self.k;

            let query_diff = curr_query_start as isize - prev_query_end as isize;
            let ref_diff = curr_ref_start as isize - prev_ref_end as isize;

            if ref_diff > 0 && query_diff > 0 {
                let query_part = &query[prev_query_end..prev_query_end + query_diff as usize];
                let ref_part = &refseq[prev_ref_end..prev_ref_end + ref_diff as usize];

                if ref_diff == query_diff
                    && let Some(hamming_aligned) = hamming_align_global(
                        query_part,
                        ref_part,
                        self.scores.match_,
                        self.scores.mismatch,
                    )
                {
                    let len = query_diff as i32;
                    let match_ = self.scores.match_ as i32;
                    let hamming_score = hamming_aligned.score as i32;
                    let best_possible_alignment_score =
                        match_ * (len - 1) - 2 * self.scores.gap_open as i32;
                    if hamming_score > best_possible_alignment_score
                        || hamming_score > match_ * ((len as f32) * 0.85).ceil() as i32
                    {
                        score += hamming_score;
                        cigar.extend(&hamming_aligned.cigar);

                        score += self.k as i32 * self.scores.match_ as i32;
                        cigar.push(CigarOperation::Eq, self.k);
                        continue;
                    }
                }

                let aligned = self
                    .simd_aligner
                    .borrow_mut()
                    .global_alignment(query_part, ref_part, None);

                score += aligned.score;
                cigar.extend(&aligned.cigar);

                score += self.k as i32 * self.scores.match_ as i32;
                cigar.push(CigarOperation::Eq, self.k);
            } else {
                // Overlap between anchors, no need to align
                if ref_diff < query_diff {
                    let inserted_part = (query_diff - ref_diff) as usize;

                    score += -(self.scores.gap_open as i32)
                        + (inserted_part as i32 - 1) * -(self.scores.gap_extend as i32);
                    cigar.push(CigarOperation::Insertion, inserted_part);

                    let matching_part = (self.k as isize + ref_diff) as usize;
                    score += matching_part as i32 * self.scores.match_ as i32;
                    cigar.push(CigarOperation::Eq, matching_part);
                } else if ref_diff > query_diff {
                    let deleted_part = (ref_diff - query_diff) as usize;
                    score += -(self.scores.gap_open as i32)
                        + (deleted_part as i32 - 1) * -(self.scores.gap_extend as i32);
                    cigar.push(CigarOperation::Deletion, deleted_part);

                    let matching_part = (self.k as isize + query_diff) as usize;
                    score += matching_part as i32 * self.scores.match_ as i32;
                    cigar.push(CigarOperation::Eq, matching_part);
                } else {
                    let matching_part = (self.k as isize + query_diff) as usize;
                    score += matching_part as i32 * self.scores.match_ as i32;
                    cigar.push(CigarOperation::Eq, matching_part);
                }
            }
        }

        let AlignmentResult {
            cigar: end_cigar,
            ref_end,
            query_end,
            score: end_score,
            ..
        } = self.align_after_last_anchor(query, refseq, anchors.first()?, padding);

        cigar.extend(&end_cigar);
        score += end_score;
        let edit_distance = cigar.edit_distance();

        if score > 0 {
            Some(AlignmentInfo {
                cigar,
                edit_distance,
                ref_start,
                ref_end,
                query_start,
                query_end,
                score: score as u32,
            })
        } else {
            None
        }
    }

    pub fn realign_insertion(
        &self,
        inserted: &[u8],
        left_reference: &[u8],
        right_reference: &[u8],
        band: usize,
    ) -> SplitReferenceAlignment {
        self.simd_aligner.borrow_mut().split_reference_alignment(
            inserted,
            left_reference,
            right_reference,
            Some(band),
        )
    }

    /// Returns how far the inserted bases reach into the reference on either side of
    /// the insertion point, counted in reference bases: backward into
    /// `left_reference`, then forward into `right_reference`. Their sum
    /// estimates the length of the repeat unit.
    pub fn insertion_reach(
        &self,
        inserted: &[u8],
        left_reference: &[u8],
        right_reference: &[u8],
        band: usize,
    ) -> (usize, usize) {
        let mut aligner = self.simd_aligner.borrow_mut();
        let into_left =
            aligner.local_start_alignment(inserted, left_reference, Some(band), false, None);
        let into_right =
            aligner.local_end_alignment(inserted, right_reference, Some(band), false, None);
        (
            left_reference.len() - into_left.ref_start,
            into_right.ref_end,
        )
    }

    /// Aligns the inserted bases against `tiled_reference`, the repeat unit
    /// tiled once per extra copy.
    pub fn realign_copies(
        &self,
        inserted: &[u8],
        tiled_reference: &[u8],
        band: usize,
    ) -> AlignmentResult {
        self.simd_aligner
            .borrow_mut()
            .global_alignment(inserted, tiled_reference, Some(band))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::anchors;

    #[test]
    fn extend_piecewise_matching() {
        let aligner = PiecewiseAligner::new(
            Scores {
                match_: 2,
                mismatch: 8,
                gap_open: 12,
                gap_extend: 1,
                end_bonus: 10,
            },
            5,
            1024,
            0,
            1036,
        );
        let query = b"AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA";
        let refseq = b"AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA";
        let anchors = anchors![(40, 30), (30, 20), (20, 10), (10, 0)];
        let result = aligner
            .extend_piecewise(query, refseq, &anchors, 5)
            .unwrap();
        assert_eq!(result.score, 50 * 2 + 10 * 2);
        assert_eq!(result.edit_distance, 0);
        assert_eq!(result.query_start, 0);
        assert_eq!(result.query_end, 50);
        assert_eq!(result.ref_start, 10);
        assert_eq!(result.ref_end, 60);
        assert_eq!(result.cigar.to_string(), "50=");
    }

    #[test]
    fn extend_piecewise_capped_extension() {
        let scores = Scores {
            match_: 2,
            mismatch: 8,
            gap_open: 12,
            gap_extend: 1,
            end_bonus: 10,
        };
        let query = b"AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA";
        let refseq = b"AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA";
        let anchors = anchors![(40, 30), (30, 20), (20, 10)];

        let uncapped = PiecewiseAligner::new(scores, 5, 1024, 0, 1036)
            .extend_piecewise(query, refseq, &anchors, 5)
            .unwrap();
        assert_eq!(uncapped.query_start, 0);
        assert_eq!(uncapped.query_end, 50);
        assert_eq!(uncapped.score, 2 * 50 + 2 * 10);

        let capped = PiecewiseAligner::new(scores, 5, 1024, 4, 1036)
            .extend_piecewise(query, refseq, &anchors, 5)
            .unwrap();
        assert_eq!(capped.query_start, 6);
        assert_eq!(capped.query_end, 39);
        assert_eq!(capped.cigar.to_string(), "33=");
        // Neither end is an end of the read, so no end bonus
        assert_eq!(capped.score, 2 * 33);
    }

    #[test]
    fn extend_piecewise_unmappable() {
        let aligner = PiecewiseAligner::new(
            Scores {
                match_: 2,
                mismatch: 8,
                gap_open: 12,
                gap_extend: 1,
                end_bonus: 10,
            },
            5,
            1024,
            0,
            1036,
        );
        let query = b"AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA";
        let refseq = b"TTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTT";
        let anchors = anchors![(30, 20), (20, 20), (10, 10),];
        let result = aligner.extend_piecewise(query, refseq, &anchors, 5);
        assert!(result.is_none());
    }

    #[test]
    #[allow(clippy::identity_op)]
    fn extend_piecewise_overlapping_anchors() {
        let aligner = PiecewiseAligner::new(
            Scores {
                match_: 2,
                mismatch: 8,
                gap_open: 12,
                gap_extend: 1,
                end_bonus: 10,
            },
            5,
            1024,
            0,
            1036,
        );
        let query = b"AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA";
        let refseq =
            b"AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA";
        let anchors = anchors![
            (40, 30),
            (37, 27),
            (35, 25),
            (30, 20),
            (25, 20),
            (20, 15),
            (10, 5),
        ];
        let result = aligner
            .extend_piecewise(query, refseq, &anchors, 5)
            .unwrap();
        assert_eq!(result.score, 50 * 2 + 10 * 2 - 12 - 4 * 1);
        assert_eq!(result.edit_distance, 5);
        assert_eq!(result.query_start, 0);
        assert_eq!(result.query_end, 50);
        assert_eq!(result.ref_start, 5);
        assert_eq!(result.ref_end, 60);
        assert_eq!(result.cigar.to_string(), "25=5D25=");
    }

    #[test]
    fn extend_piecewise_complex() {
        let aligner = PiecewiseAligner::new(
            Scores {
                match_: 2,
                mismatch: 8,
                gap_open: 12,
                gap_extend: 1,
                end_bonus: 10,
            },
            5,
            1024,
            0,
            1036,
        );
        let query = b"CTTTTAAAAATTTTAAAAATGGTTTCAAAAATTCCTAAAAATTTTTCCCCC";
        let refseq = b"TTTTTAAAAATTTTTAAAAATTTTTAAAAATTTTTAAAAATTTTTAAAAA";
        let anchors = anchors![(35, 36), (15, 14), (5, 5),];
        let result = aligner
            .extend_piecewise(query, refseq, &anchors, 5)
            .unwrap();
        assert_eq!(
            result.score,
            (13 + 6 + 3 + 7 + 11) * 2 + 10 - 12 * 2 - 1 - 8 * 4
        );
        assert_eq!(result.edit_distance, 7);
        assert_eq!(result.query_start, 0);
        assert_eq!(result.query_end, 46);
        assert_eq!(result.ref_start, 0);
        assert_eq!(result.ref_end, 45);
        assert_eq!(result.cigar.to_string(), "1X9=1D10=2I3=1X7=2X11=");
    }
}
