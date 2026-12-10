use std::ops::Range;

use crate::aligner::Scores;
use crate::cigar::{Cigar, CigarOperation, OpLen, query_ref_len};
use crate::duplications::query_ref_span;
use crate::modes::align::Alignment;
use crate::packed_seq::PackedSeqSlice;
use crate::read::Read;
use crate::refseq::RefSequence;

/// Minimum length required for an indel to be included in a group for
/// collapsing
const MIN_INDEL_LENGTH: usize = 20;

/// Maximum reference distance between consecutive indels of a group
const MAX_DISTANCE: usize = 500;

/// Maximum reference span of an indel group considered for collapsing. Limits
/// the amount of sequence that needs to be re-aligned.
const MAX_GROUP_SPAN: usize = 20_000;

/// Gap open penalty used when evaluating indel collapsing instead of the
/// aligner's default penalty. A higher penalty makes merging multiple indels
/// more favorable by increasing the cost of keeping them as separate gaps.
const COLLAPSE_GAP_OPEN: u8 = 24;

/// Collapses groups of nearby indels into single indels. Updates the
/// alignment's score, edit distance, reference span and start position if any
/// groups of indels were collapsed.
pub fn collapse(alignment: &mut Alignment, refseq: &RefSequence, read: &Read, scores: &Scores) {
    if !alignment.gapped || alignment.cigar.ops().len() < 3 {
        return;
    }

    let query = if alignment.is_revcomp {
        read.rc()
    } else {
        read.seq()
    };
    let contig = refseq.contig(alignment.contig_id);

    let run_scores = Scores {
        gap_open: COLLAPSE_GAP_OPEN,
        ..*scores
    };

    // The first pass collapse only indels of the same type into one large
    // indel, it uses `COLLAPSE_GAP_OPEN`.
    let mut collapsed = collapse_pass(alignment, &contig, query, &run_scores, true);
    //  The second pass can mix insertions and deletions, to collapse multiple
    //  different events in one, it uses the aligner's scores.
    collapsed |= collapse_pass(alignment, &contig, query, scores, false);

    if !collapsed {
        return;
    }

    let unclipped_ends =
        (alignment.soft_clip_left == 0) as u32 + (alignment.soft_clip_right == 0) as u32;
    alignment.edit_distance = alignment.cigar.edit_distance();
    alignment.ref_span = query_ref_span(&alignment.cigar).1;
    alignment.score =
        (scores.score(&alignment.cigar) + (unclipped_ends * scores.end_bonus) as i32) as u32;
}

/// Attempts to collapse each group of indels into a single indel using the
/// given scoring scheme. Returns whether any groups of indels were collapsed.
///
/// `same_direction` decides if groups include only indels of the same type
/// (`I` will not be grouped with `D`)
fn collapse_pass(
    alignment: &mut Alignment,
    contig: &PackedSeqSlice,
    query: &[u8],
    scores: &Scores,
    same_direction: bool,
) -> bool {
    let groups = indel_groups(alignment, same_direction);
    let ops = alignment.cigar.ops();

    let mut collapsed = Cigar::new();
    // How many ops have been copied or replaced so far
    let mut copied = 0;

    for group in groups {
        if group.ops.len() < 2 || group.reference.len() > MAX_GROUP_SPAN {
            continue;
        }

        let reference = contig.decode(group.reference.start, group.reference.end);
        let region = &query[group.query.clone()];
        let Some(replacement) = collapse_group(&ops[group.ops.clone()], &reference, region, scores)
        else {
            continue;
        };

        collapsed.extend_from_slice(&ops[copied..group.ops.start]);
        collapsed.extend(&replacement);
        copied = group.ops.end;
    }

    // A replaced group always ends past the first op, so `copied` is only 0
    // if nothing was replaced
    if copied == 0 {
        return false;
    }

    collapsed.extend_from_slice(&ops[copied..]);
    alignment.cigar = collapsed;

    true
}

/// A group of nearby indels and the alignment regions they cover.
struct IndelGroup {
    /// Range of CIGAR operations belonging to the group
    ops: Range<usize>,
    /// Reference interval covered by the group, in contig coordinates
    reference: Range<usize>,
    /// Read interval covered by the group
    query: Range<usize>,
    /// Type of the last indel added to the group
    last_op: CigarOperation,
}

/// Collects the groups of indels that are candidates for collapsing. An indel
/// of at least `MIN_INDEL_LENGTH` starts a group. The next indel is added to
/// the group if it is within `MAX_DISTANCE` reference bases, otherwise it
/// starts a new group. Groups with only one indel are also returned.
///
/// `same_direction` decides if groups include only indels of the same type
/// (`I` will not be grouped with `D`)
fn indel_groups(alignment: &Alignment, same_direction: bool) -> Vec<IndelGroup> {
    let mut ref_pos = alignment.contig_start;
    let mut query_pos = alignment.soft_clip_left;

    // Reference bases since the last large indel. Starts at the maximum so
    // that the first indel always starts a new group.
    let mut distance = usize::MAX;

    let mut groups: Vec<IndelGroup> = Vec::new();
    for (i, &OpLen { op, len }) in alignment.cigar.ops().iter().enumerate() {
        let (query_len, ref_len) = query_ref_len(op, len);

        let ref_start = ref_pos;
        let query_start = query_pos;

        ref_pos += ref_len;
        query_pos += query_len;

        if (op != CigarOperation::Insertion && op != CigarOperation::Deletion)
            || len < MIN_INDEL_LENGTH
        {
            distance = distance.saturating_add(ref_len);
            continue;
        }

        // `distance` is below the limit only once a group is open
        if distance <= MAX_DISTANCE && (!same_direction || groups.last().unwrap().last_op == op) {
            let group = groups.last_mut().unwrap();
            group.ops.end = i + 1;
            group.reference.end = ref_pos;
            group.query.end = query_pos;
            group.last_op = op;
        } else {
            groups.push(IndelGroup {
                ops: i..i + 1,
                reference: ref_start..ref_pos,
                query: query_start..query_pos,
                last_op: op,
            });
        }

        distance = 0;
    }

    groups
}

/// Builds a CIGAR that replaces `ops` with a single indel representing the
/// region. Returns None if it does not score better than `ops`.
fn collapse_group(ops: &[OpLen], reference: &[u8], query: &[u8], scores: &Scores) -> Option<Cigar> {
    // Whichever side of the region is longer becomes the single gap, by how much it is longer
    let deletion = reference.len().saturating_sub(query.len());
    let insertion = query.len().saturating_sub(reference.len());
    let offset = best_indel_position(reference, query, deletion, insertion);

    let mut collapsed = Cigar::new();
    push_comparison(&mut collapsed, &reference[..offset], &query[..offset]);
    // Only one of the two is a real gap, the other has a length of 0
    collapsed.push(CigarOperation::Deletion, deletion);
    collapsed.push(CigarOperation::Insertion, insertion);
    push_comparison(
        &mut collapsed,
        &reference[offset + deletion..],
        &query[offset + insertion..],
    );

    let mut original = Cigar::new();
    original.extend_from_slice(ops);

    if scores.score(&collapsed) > scores.score(&original) {
        Some(collapsed)
    } else {
        None
    }
}

/// Finds the best position for the indel in the region, one that minimizes
/// mismatches. Ties go to the leftmost position.
fn best_indel_position(reference: &[u8], query: &[u8], deletion: usize, insertion: usize) -> usize {
    let matched = reference.len().min(query.len());

    // Sweep the region from left to right, tracking how the number of
    // mismatches changes as the indel moves, and keep the position with the
    // fewest.
    let mut difference = 0;
    let mut best_difference = 0;
    let mut best_offset = 0;

    for i in 0..matched {
        // Base pair added on the left of the indel
        if query[i] != reference[i] {
            difference += 1;
        }
        // and the base pair dropped on its right
        if query[i + insertion] != reference[i + deletion] {
            difference -= 1;
        }

        if difference < best_difference {
            best_difference = difference;
            best_offset = i + 1;
        }
    }

    best_offset
}

/// Pushes one `=` or `X` per base of two sequences of equal length.
fn push_comparison(cigar: &mut Cigar, reference: &[u8], query: &[u8]) {
    debug_assert_eq!(reference.len(), query.len());

    for i in 0..reference.len() {
        if query[i] == reference[i] {
            cigar.push(CigarOperation::Eq, 1);
        } else {
            cigar.push(CigarOperation::X, 1);
        }
    }
}
