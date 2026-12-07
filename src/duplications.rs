use std::cmp::Reverse;

use crate::aligner::{Aligner, Scores};
use crate::cigar::{Cigar, CigarOperation, OpLen, query_ref_len};
use crate::details::AlignmentDetails;
use crate::modes::align::{Alignment, AlignmentWithMapq, MappingParameters};
use crate::packed_seq::PackedSeqSlice;
use crate::read::Read;
use crate::refseq::RefSequence;

/// Splits each alignment that contains a tandem duplication into one alignment per copy. Each
/// copy keeps the mapping quality of the alignment it came from.
///
/// The returned alignments keep the order of the input alignments: the copies of the first
/// input alignment come first, then those of the second, and so on. The copies of one input
/// alignment are sorted by score, best first. With the primary alignment passed first, the
/// first returned alignment is therefore the best copy of the primary.
pub fn split_duplications(
    aligner: &Aligner,
    refseq: &RefSequence,
    read: &Read,
    alignments: Vec<AlignmentWithMapq>,
    parameters: &MappingParameters,
    details: &mut AlignmentDetails,
) -> Vec<AlignmentWithMapq> {
    let mut resolved = Vec::new();
    for AlignmentWithMapq { alignment, mapq } in alignments {
        let mut split = reinterpret_insertions(
            aligner,
            alignment,
            refseq,
            read,
            parameters.min_duplication_length,
            parameters.min_duplication_matches,
            parameters.min_repeat_unit_length,
            parameters.duplication_band,
            details,
        );

        // Sort only within one split, so that the copies of the primary alignment stay ahead of
        // those of the supplementary alignment
        split.sort_by_key(|alignment| Reverse(alignment.score));
        resolved.extend(
            split
                .into_iter()
                .map(|alignment| AlignmentWithMapq { alignment, mapq }),
        );
    }

    resolved
}

/// Cuts the alignment into one alignment per copy wherever an insertion of at least `min_length`
/// bases turns out to be a tandem duplication of a repeat unit of at least `min_unit` bases. A
/// `min_length` of zero turns this off. Always returns at least the alignment it was given.
pub fn reinterpret_insertions(
    aligner: &Aligner,
    alignment: Alignment,
    refseq: &RefSequence,
    read: &Read,
    min_length: usize,
    min_matches: f32,
    min_unit: usize,
    band: usize,
    details: &mut AlignmentDetails,
) -> Vec<Alignment> {
    if min_length == 0 {
        return vec![alignment];
    }
    let query = if alignment.is_revcomp {
        read.rc()
    } else {
        read.seq()
    };
    let contig = refseq.contig(alignment.contig_id);

    let mut alignments = Vec::new();
    let mut current_cigar = Cigar::new();
    let mut current_start = alignment.contig_start;
    let mut current_clip_left = alignment.soft_clip_left;
    let mut ref_pos = alignment.contig_start;
    let mut query_pos = alignment.soft_clip_left;
    let mut duplications = 0;
    let mut multi_copy_duplications = 0;

    for OpLen { op, len } in alignment.cigar.iter() {
        if op == CigarOperation::Insertion
            && len >= min_length
            && let Some(duplication) = find_duplication(
                aligner,
                &contig,
                &query[query_pos..query_pos + len],
                ref_pos,
                min_length,
                min_matches,
                min_unit,
                band,
                details,
            )
            && let Some(inner_alignments) = build_inner_alignments(
                &alignment,
                &duplication,
                query_pos,
                query.len(),
                &aligner.scores,
            )
        {
            // The head arm carries the alignment being built on past the insertion point, and
            // the tail arm opens the next one at the last copy.
            let mut upstream = current_cigar.clone();
            upstream.extend(&duplication.head.cigar);

            if let Some(head) = build_alignment(
                &alignment,
                upstream,
                current_start,
                current_clip_left,
                query.len(),
                &aligner.scores,
            ) {
                duplications += 1;
                if !duplication.inner.is_empty() {
                    multi_copy_duplications += 1;
                }

                alignments.push(head);
                alignments.extend(inner_alignments);
                current_cigar = duplication.tail.cigar;
                current_start = duplication.tail.contig_start;
                current_clip_left = query_pos + duplication.tail.query_start;
                query_pos += len;
                continue;
            }
        }

        current_cigar.push(op, len);
        let (query_len, ref_len) = query_ref_len(op, len);
        query_pos += query_len;
        ref_pos += ref_len;
    }

    if alignments.is_empty() {
        return vec![alignment];
    }

    let Some(last) = build_alignment(
        &alignment,
        current_cigar,
        current_start,
        current_clip_left,
        query.len(),
        &aligner.scores,
    ) else {
        return vec![alignment];
    };
    alignments.push(last);
    details.duplications += duplications;
    details.multi_copy_duplications += multi_copy_duplications;
    details.duplication_copies += alignments.len() - 1;

    alignments
}

struct Duplication {
    head: DuplicatedCopy,
    inner: Vec<DuplicatedCopy>,
    tail: DuplicatedCopy,
}

struct DuplicatedCopy {
    contig_start: usize,
    query_start: usize,
    cigar: Cigar,
}

/// Describes the insertion as extra copies of the repeat unit it sits in. Returns the copies,
/// or None when the inserted bases are not a tandem duplication.
///
/// The multi-copy detection is tried first. It depends on an estimate of the repeat unit,
/// which is never exact, so when it fails or is rejected the two-copy detection, which needs
/// no repeat unit, can still describe the insertion as one extra copy.
fn find_duplication(
    aligner: &Aligner,
    contig: &PackedSeqSlice,
    insertion: &[u8],
    ref_pos: usize,
    min_length: usize,
    min_matches: f32,
    min_unit: usize,
    band: usize,
    details: &mut AlignmentDetails,
) -> Option<Duplication> {
    details.duplication_candidates += 1;
    let len = insertion.len();
    let padding = len + band;
    let left_start = ref_pos.saturating_sub(padding);
    let right_end = (ref_pos + padding).min(contig.len());
    let left_reference = contig.decode(left_start, ref_pos);
    let right_reference = contig.decode(ref_pos, right_end);

    if let Some(duplication) = find_multi_copy_duplication(
        aligner,
        insertion,
        &left_reference,
        &right_reference,
        ref_pos,
        min_matches,
        min_unit,
        band,
    ) {
        return Some(duplication);
    }

    find_two_copy_duplication(
        aligner,
        insertion,
        &left_reference,
        &right_reference,
        ref_pos,
        min_length,
        min_matches,
        band,
    )
}

/// Describes the insertion as one extra copy of the repeat unit next to it, so the duplication
/// has exactly two copies. Returns the head and the tail copy, or None if the two together
/// cover fewer than `min_length` reference bases or match less than `min_matches` of the
/// insertion.
fn find_two_copy_duplication(
    aligner: &Aligner,
    insertion: &[u8],
    left_reference: &[u8],
    right_reference: &[u8],
    ref_pos: usize,
    min_length: usize,
    min_matches: f32,
    band: usize,
) -> Option<Duplication> {
    let split = aligner.realign_insertion(insertion, left_reference, right_reference, band)?;
    let copy_len =
        (split.head.ref_end - split.head.ref_start) + (split.tail.ref_end - split.tail.ref_start);
    if copy_len < min_length {
        return None;
    }

    // Matched bases over the insertion length is a cheap proxy for the identity of the copies.
    let matched = split.head.cigar.matches() + split.tail.cigar.matches();
    if (matched as f32) < min_matches * insertion.len() as f32 {
        return None;
    }

    Some(Duplication {
        head: DuplicatedCopy {
            contig_start: ref_pos,
            query_start: 0,
            cigar: split.head.cigar,
        },
        inner: vec![],
        tail: DuplicatedCopy {
            contig_start: ref_pos - left_reference.len() + split.tail.ref_start,
            query_start: split.tail.query_start,
            cigar: split.tail.cigar,
        },
    })
}

/// Describes the insertion as more than one extra copy of the repeat unit, so the duplication
/// has more than two copies. Returns the copies, or None if the repeat unit is shorter than
/// `min_unit`, the duplication has fewer than two extra copies, an inner copy is shorter than
/// `min_unit`, or the copies do not pass the score and `min_matches` checks.
fn find_multi_copy_duplication(
    aligner: &Aligner,
    insertion: &[u8],
    left_reference: &[u8],
    right_reference: &[u8],
    ref_pos: usize,
    min_matches: f32,
    min_unit: usize,
    band: usize,
) -> Option<Duplication> {
    // Approximate repeat unit length
    let (backward, forward) =
        aligner.insertion_reach(insertion, left_reference, right_reference, band)?;
    let unit_len = forward + backward;
    if unit_len < min_unit {
        return None;
    }

    // Estimated number of extra copies: we need at least 2 to continue
    let copy_count = (insertion.len() as f64 / unit_len as f64).round() as usize;
    if copy_count < 2 {
        return None;
    }

    // The insertion starts in the middle of the repeat unit, so the unit is tiled from the
    // insertion point on: the bases of the unit that follow it, then the ones that precede
    // it, repeated copy_count times.
    let unit_prefix = &right_reference[..forward];
    let unit_suffix = &left_reference[left_reference.len() - backward..];
    let mut tiled_reference = Vec::with_capacity(unit_len * copy_count);
    for _ in 0..copy_count {
        tiled_reference.extend_from_slice(unit_prefix);
        tiled_reference.extend_from_slice(unit_suffix);
    }

    // Aligning the insertion against the tiled reference
    let tiled_alignment = aligner.global_alignment(insertion, &tiled_reference, band)?;

    // Cut the cigar of the tiled_alignment to get the cigar of each copy. The head only
    // reaches the end of the unit it starts in, the copies after it span a whole unit each
    // and the tail is what is left over.
    let mut copy_lengths = vec![unit_len; copy_count];
    copy_lengths[0] = forward;
    let copy_cigars = tiled_alignment.cigar.split_into(&copy_lengths);

    // Separate first, last and inner copies
    let [first, inner_cigars @ .., last] = &copy_cigars[..] else {
        return None;
    };

    // Start of the repeat unit on the reference
    let unit_start = ref_pos - backward;

    // Head copy, deletions trimmed at its end
    let mut cigar = first.clone();
    if let Some(last_op) = cigar.last()
        && last_op.op == CigarOperation::Deletion
    {
        cigar.pop();
    }
    let (mut query_start, _) = query_ref_span(&cigar);
    let head = DuplicatedCopy {
        contig_start: ref_pos,
        query_start: 0,
        cigar,
    };

    // Inner copies, deletions trimmed on both ends
    let mut inner = Vec::with_capacity(inner_cigars.len());
    for copy_cigar in inner_cigars {
        let mut cigar = copy_cigar.clone();
        if let Some(last_op) = cigar.last()
            && last_op.op == CigarOperation::Deletion
        {
            cigar.pop();
        }

        let mut ref_skip = 0;
        if let Some(first_op) = cigar.first()
            && first_op.op == CigarOperation::Deletion
        {
            cigar.pop_front();
            ref_skip = first_op.len;
        }

        if cigar.is_empty() {
            continue;
        }

        // The multi-copy detection fails if an inner copy scores zero or less, or
        // covers fewer read bases than `min_unit`.
        let (query_span, _) = query_ref_span(&cigar);
        if aligner.scores.score(&cigar) <= 0 || query_span < min_unit {
            return None;
        }

        inner.push(DuplicatedCopy {
            contig_start: unit_start + ref_skip,
            query_start,
            cigar,
        });

        query_start += query_span;
    }

    // Tail copy, deletions trimmed at its front
    let mut cigar = last.clone();
    let mut ref_skip = 0;
    if let Some(first_op) = cigar.first()
        && first_op.op == CigarOperation::Deletion
    {
        cigar.pop_front();
        ref_skip = first_op.len;
    }
    let tail = DuplicatedCopy {
        contig_start: unit_start + ref_skip,
        query_start,
        cigar,
    };

    // Matched bases over the insertion length is a cheap proxy for the identity of the copies.
    let mut matched = head.cigar.matches() + tail.cigar.matches();
    for copy in &inner {
        matched += copy.cigar.matches();
    }
    if (matched as f32) < min_matches * insertion.len() as f32 {
        return None;
    }

    Some(Duplication { head, inner, tail })
}

/// Builds an alignment for every copy between the head and the tail of a multi-copy
/// duplication. Returns None if one of them aligns nothing or has a score <= 0.
fn build_inner_alignments(
    source: &Alignment,
    duplication: &Duplication,
    query_pos: usize,
    read_len: usize,
    scores: &Scores,
) -> Option<Vec<Alignment>> {
    let mut alignments = Vec::with_capacity(duplication.inner.len());
    for copy in &duplication.inner {
        alignments.push(build_alignment(
            source,
            copy.cigar.clone(),
            copy.contig_start,
            query_pos + copy.query_start,
            read_len,
            scores,
        )?);
    }

    Some(alignments)
}

/// Makes an alignment for one copy of a duplication split. It needs its own
/// cigar, reference start, soft clips, score and edit distance, the rest comes
/// from the original alignment. Returns None if it aligns nothing or scores zero or less.
fn build_alignment(
    source: &Alignment,
    cigar: Cigar,
    ref_start: usize,
    soft_clip_left: usize,
    read_len: usize,
    scores: &Scores,
) -> Option<Alignment> {
    if cigar.is_empty() {
        return None;
    }
    let (query_span, ref_span) = query_ref_span(&cigar);
    let soft_clip_right = read_len - (soft_clip_left + query_span);
    let unclipped_ends = (soft_clip_left == 0) as u32 + (soft_clip_right == 0) as u32;
    let score = scores.score(&cigar) + (unclipped_ends * scores.end_bonus) as i32;
    if score <= 0 {
        return None;
    }

    Some(Alignment {
        contig_id: source.contig_id,
        is_revcomp: source.is_revcomp,
        contig_start: ref_start,
        ref_span,
        soft_clip_left,
        soft_clip_right,
        edit_distance: cigar.edit_distance(),
        score: score as u32,
        cigar,
        gapped: source.gapped,
        anchors: source.anchors,
        collisions: source.collisions,
    })
}

// TODO: move query_ref_span and query_ref_len elsewhere
pub fn query_ref_span(cigar: &Cigar) -> (usize, usize) {
    let mut query = 0;
    let mut reference = 0;

    for OpLen { op, len } in cigar.iter() {
        let (q, r) = query_ref_len(op, len);
        query += q;
        reference += r;
    }

    (query, reference)
}
