use crate::aligner::Scores;
use crate::cigar::{Cigar, CigarOperation, OpLen};
use crate::duplications::{query_ref_len, query_ref_span};
use crate::modes::align::Alignment;
use crate::packed_seq::PackedSeqSlice;
use crate::read::Read;
use crate::refseq::RefSequence;

/// Writes every indel at its leftmost position, giving the same insertion or deletion the same
/// position in every read carrying it. An indel is shifted left for as long as it keeps covering
/// the same sequence.
pub fn left_shift_indels(
    alignment: &mut Alignment,
    refseq: &RefSequence,
    read: &Read,
    scores: &Scores,
) {
    // An ungapped alignment has no indel to shift
    if !alignment.gapped || alignment.cigar.iter().len() < 3 {
        return;
    }

    let query = if alignment.is_revcomp {
        read.rc()
    } else {
        read.seq()
    };
    let contig = refseq.contig(alignment.contig_id);

    // Tracks if any indel was shifted, if not we don't have to rebuild the
    // cigar
    let mut shifted = false;
    // Tracks if a match was emptied (length of 0), if so we need to normalize
    // the cigar
    let mut normalize = false;

    // TODO: bypass the with_m() conversion
    let mut cigar = alignment.cigar.with_m();

    let ops = cigar.ops_mut();

    // The loop skips the first and the last operation, so the first one is counted here
    let (query_len, ref_len) = query_ref_len(ops[0].op, ops[0].len);
    let mut ref_pos = alignment.contig_start + ref_len;
    let mut query_pos = alignment.soft_clip_left + query_len;

    for i in 1..ops.len() - 1 {
        let OpLen { op, len } = ops[i];

        // Left shift only indels surrounded by `M` operations
        if (op == CigarOperation::Insertion || op == CigarOperation::Deletion)
            && ops[i - 1].op == CigarOperation::Match
            && ops[i + 1].op == CigarOperation::Match
        {
            let shift = max_left_shift(ops, i, &contig, query, ref_pos, query_pos);
            ops[i - 1].len -= shift;
            ops[i + 1].len += shift;

            ref_pos -= shift;
            query_pos -= shift;

            shifted = shifted || shift > 0;
            normalize = normalize || ops[i - 1].len == 0;
        }

        let (query_len, ref_len) = query_ref_len(op, len);

        ref_pos += ref_len;
        query_pos += query_len;
    }

    if !shifted {
        return;
    }

    let query_end = query.len() - alignment.soft_clip_right;
    let ref_end = alignment.contig_start + query_ref_span(&cigar).1;
    let reference = contig.decode(alignment.contig_start, ref_end);
    alignment.cigar = cigar.with_eqx(&query[alignment.soft_clip_left..query_end], &reference);

    if normalize {
        normalize_cigar(alignment, scores);
    }
}

/// Returns how far left the indel at `index` can shift. A deletion covers bases of the reference
/// and an insertion bases of the read, so the comparison stays within the sequence it covers.
fn max_left_shift(
    ops: &[OpLen],
    index: usize,
    contig: &PackedSeqSlice,
    query: &[u8],
    ref_pos: usize,
    query_pos: usize,
) -> usize {
    let len = ops[index].len;
    let limit = ops[index - 1].len;

    let mut shift = 0;

    if ops[index].op == CigarOperation::Deletion {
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

/// Removes empty operations, merges neighbouring indels of the same kind and removes a leading
/// deletion. The score follows from the cigar, so it is recomputed too.
fn normalize_cigar(alignment: &mut Alignment, scores: &Scores) {
    let mut cigar = Cigar::with_capacity(alignment.cigar.iter().len());

    for OpLen { op, len } in alignment.cigar.iter() {
        if len == 0 {
            continue;
        }

        // The read does not cover a leading deletion, so the alignment starts after it
        if cigar.is_empty() && op == CigarOperation::Deletion {
            alignment.contig_start += len;
            alignment.ref_span -= len;
            alignment.edit_distance -= len;
            continue;
        }

        cigar.push(op, len);
    }

    alignment.cigar = cigar;

    // A merge of two indels saves a gap open, so the score is recomputed
    let unclipped_ends =
        (alignment.soft_clip_left == 0) as u32 + (alignment.soft_clip_right == 0) as u32;
    alignment.score =
        (scores.score(&alignment.cigar) + (unclipped_ends * scores.end_bonus) as i32) as u32;
}
