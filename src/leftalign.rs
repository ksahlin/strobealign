//! Left-aligning indels
//!
//! - When aligning repetitive sequences, there can be multiple optimal alignments that
//!   differ only in where indels are placed.
//! - By convention, read aligners should choose the representation that places each
//!   indel as far left as possible, called left-aligning indels. This is also expected
//!   by some downstream tools.
//! - Our piecewise aligner does not necessarily find alignments where indels are
//!   left-aligned, so we do this in a separate step (in this module).
//!
//! The basic algorithm for left-aligning indels (implemented in `max_left_shift`)
//! repeatedly checks whether the base preceding the inserted or deleted sequence is the
//! same as the last base of the inserted or deleted sequence. If so, the indel can be
//! shifted one to the left.
//!
//! For example, assume we have this alignment (uppercase letters mark which bases are
//! compared):
//!
//! ```text
//! ttaGaGtt
//! ttcg--tt
//! ```
//!
//! The bases are identical, so the indel can be shifted one to the left:
//!
//! ```text
//! ttAgAgtt
//! ttc--gtt
//! ```
//!
//! This gives the final result where the indel can not be shifted further:
//!
//! ```text
//! tTaGagtt
//! tt--cgtt
//! ```
//!
//! Some further considerations:
//!
//! - If a deletion is shifted to the beginning of the alignment, it needs to be removed
//!   entirely and the alignment score needs to be recomputed.
//! - Most of the complexity below arises because we use CIGAR strings to represent
//!   alignments.

use crate::aligner::Scores;
use crate::cigar::{Cigar, CigarOperation, OpLen};
use crate::modes::align::Alignment;
use crate::packed_seq::PackedSeqSlice;
use crate::read::Read;
use crate::refseq::RefSequence;

/// Shifts every indel of the alignment to its leftmost position, updating the CIGAR, the
/// score and, if a leading deletion is dropped, the alignment start. An indel is shifted
/// for as long as it keeps covering the same sequence.
///
/// Running this on every alignment keeps indel placement consistent across them, so the
/// same indel gets the same position in every read carrying it.
pub fn left_align_indels(
    alignment: &mut Alignment,
    refseq: &RefSequence,
    read: &Read,
    scores: &Scores,
) {
    // An ungapped alignment has no indel to shift
    if !alignment.gapped || alignment.cigar.len() < 3 {
        return;
    }

    let query = if alignment.is_revcomp {
        read.rc()
    } else {
        read.seq()
    };
    let contig = refseq.contig(alignment.contig_id);

    let ops = alignment.cigar.ops();
    let mut indels = shifted_indels(
        ops,
        &contig,
        query,
        alignment.contig_start,
        alignment.soft_clip_left,
    );

    // Early return if no indels in the CIGAR
    let Some(&(oplen, position)) = indels.first() else {
        return;
    };

    // Remove deletion starting the alignment
    if position == 0 && oplen.op == CigarOperation::Deletion {
        alignment.contig_start += oplen.len;
        alignment.ref_span -= oplen.len;
        alignment.edit_distance -= oplen.len;
        indels.remove(0);
    }

    alignment.cigar = place_indels(ops, &indels);

    // Rescore the alignment
    let unclipped_ends =
        (alignment.soft_clip_left == 0) as u32 + (alignment.soft_clip_right == 0) as u32;
    alignment.score =
        (scores.score(&alignment.cigar) + (unclipped_ends * scores.end_bonus) as i32) as u32;
}

/// Returns every indel of the cigar with the leftmost position it can take:
/// the matching (`=` and `X`) bases to its left, minus its left shift.
fn shifted_indels(
    ops: &[OpLen],
    contig: &PackedSeqSlice,
    query: &[u8],
    contig_start: usize,
    soft_clip_left: usize,
) -> Vec<(OpLen, usize)> {
    let mut indels = Vec::new();

    let mut ref_pos = contig_start;
    let mut query_pos = soft_clip_left;

    // Matching bases up to the operation
    let mut matched = 0;
    // Position of the last indel
    let mut previous_position = 0;

    for i in 0..ops.len() {
        let OpLen { op, len } = ops[i];

        if op != CigarOperation::Insertion && op != CigarOperation::Deletion {
            matched += len;
            ref_pos += len;
            query_pos += len;
            continue;
        }

        // Left shift only indels surrounded by `=` or `X` operations, with the
        // position of the previous indel the limit
        let mut shift = 0;
        if (i > 0 && i + 1 < ops.len())
            && (ops[i - 1].op == CigarOperation::Eq || ops[i - 1].op == CigarOperation::X)
            && (ops[i + 1].op == CigarOperation::Eq || ops[i + 1].op == CigarOperation::X)
        {
            shift = max_left_shift(
                &ops[i],
                contig,
                query,
                ref_pos,
                query_pos,
                matched - previous_position,
            );
        }

        previous_position = matched - shift;
        indels.push((ops[i], previous_position));

        if op == CigarOperation::Deletion {
            ref_pos += len;
        } else {
            query_pos += len;
        }
    }

    indels
}

/// Writes the cigar with every indel at its shifted position. A shift changes
/// how many matching bases fall to the left of an indel but never the order of
/// those bases, so they are pushed as they come.
fn place_indels(ops: &[OpLen], indels: &[(OpLen, usize)]) -> Cigar {
    let mut cigar = Cigar::with_capacity(ops.len());

    // The current operation being pushed
    let mut index = 0;
    // How much of the current operation is already pushed
    let mut pushed = 0;
    // Matching bases pushed so far
    let mut matched = 0;

    for &(indel, position) in indels {
        // Insert the `=` and `X` operations before the indel
        while matched < position {
            if ops[index].op == CigarOperation::Insertion
                || ops[index].op == CigarOperation::Deletion
            {
                index += 1;
                continue;
            }

            let take = (position - matched).min(ops[index].len - pushed);
            cigar.push(ops[index].op, take);
            matched += take;
            pushed += take;

            // The operation is fully consumed, we move to the next
            if pushed == ops[index].len {
                index += 1;
                pushed = 0;
            }
        }
        // Insert the indel in the cigar
        cigar.push(indel.op, indel.len);
    }

    // Insert the last matching bases after the last indel
    while index < ops.len() {
        if ops[index].op != CigarOperation::Insertion && ops[index].op != CigarOperation::Deletion {
            cigar.push(ops[index].op, ops[index].len - pushed);
        }
        index += 1;
        pushed = 0;
    }

    cigar
}

/// Returns how far left `indel` can shift. A deletion covers bases of the reference and
/// an insertion bases of the read, so the comparison stays within the sequence it covers.
fn max_left_shift(
    indel: &OpLen,
    contig: &PackedSeqSlice,
    query: &[u8],
    ref_pos: usize,
    query_pos: usize,
    limit: usize,
) -> usize {
    let len = indel.len;
    let mut shift = 0;

    if indel.op == CigarOperation::Deletion {
        while shift < limit
            && contig.nucleotide_bits(ref_pos - 1 - shift)
                == contig.nucleotide_bits(ref_pos + len - 1 - shift)
        {
            shift += 1;
        }
    } else {
        while shift < limit && query[query_pos - 1 - shift] == query[query_pos + len - 1 - shift] {
            shift += 1;
        }
    }

    shift
}

#[cfg(test)]
mod test {
    use super::*;
    use crate::packed_seq::PackedSeq;
    use crate::refseq::ContigType;
    use std::str::FromStr;

    #[test]
    fn leading_deletion_is_removed() {
        let refseq = RefSequence::new(
            PackedSeq::from_slice(b"AAAACGTACGTA"),
            vec![0],
            vec!["contig".to_string()],
            vec![ContigType::Regular],
        )
        .unwrap();
        let mut alignment = Alignment {
            contig_id: 0,
            contig_start: 0,
            cigar: Cigar::from_str("3= 1D 8=").unwrap(),
            edit_distance: 1,
            soft_clip_left: 0,
            soft_clip_right: 0,
            score: 0,
            ref_span: 12,
            is_revcomp: false,
            gapped: true,
            anchors: 0,
            collisions: 0,
        };

        let read = Read::new(b"AAACGTACGTA");
        left_align_indels(&mut alignment, &refseq, &read, &Scores::default());

        assert_eq!(alignment.cigar.to_string(), "11=");
        assert_eq!(alignment.contig_start, 1);
        assert_eq!(alignment.ref_span, 11);
        assert_eq!(alignment.edit_distance, 0);
        assert_eq!(alignment.score, 11 * 2 + 2 * 10);
    }

    #[test]
    fn neighbouring_deletions_are_merged() {
        let refseq = RefSequence::new(
            PackedSeq::from_slice(b"ACGATTTTGCAT"),
            vec![0],
            vec!["contig".to_string()],
            vec![ContigType::Regular],
        )
        .unwrap();
        let mut alignment = Alignment {
            contig_id: 0,
            contig_start: 0,
            cigar: Cigar::from_str("4= 1D 2= 1D 4=").unwrap(),
            edit_distance: 2,
            soft_clip_left: 0,
            soft_clip_right: 0,
            score: 0,
            ref_span: 12,
            is_revcomp: false,
            gapped: true,
            anchors: 0,
            collisions: 0,
        };

        let read = Read::new(b"ACGATTGCAT");
        left_align_indels(&mut alignment, &refseq, &read, &Scores::default());

        assert_eq!(alignment.cigar.to_string(), "4=2D6=");
        assert_eq!(alignment.contig_start, 0);
        assert_eq!(alignment.ref_span, 12);
        assert_eq!(alignment.edit_distance, 2);
        assert_eq!(alignment.score, 10 * 2 - (12 + 1) + 2 * 10);
    }
}
