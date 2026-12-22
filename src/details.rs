//! Statistics about mapping a single or multiple reads

use std::ops;

use crate::hit::HitsDetails;

#[derive(Default, Debug, Clone)]
pub struct ChainDetails {
    pub n_reads: usize,

    pub n_randstrobes: usize,

    pub n_anchors: usize,

    /// Number of chains found
    pub n_chains: usize,

    pub time_randstrobes: f64,
    pub time_find_hits: f64,
    pub time_sort_anchors: f64,
    pub time_chaining: f64,
    pub time_sort_chains: f64,
}

impl ops::AddAssign<ChainDetails> for ChainDetails {
    fn add_assign(&mut self, rhs: ChainDetails) {
        self.n_reads += rhs.n_reads;
        self.n_randstrobes += rhs.n_randstrobes;
        self.n_anchors += rhs.n_anchors;
        self.n_chains += rhs.n_chains;
        self.time_randstrobes += rhs.time_randstrobes;
        self.time_find_hits += rhs.time_find_hits;
        self.time_sort_anchors += rhs.time_sort_anchors;
        self.time_chaining += rhs.time_chaining;
        self.time_sort_chains += rhs.time_sort_chains;
    }
}

/// Collective details about hit finding, chaining and alignment
#[derive(Default, Debug, Clone)]
pub struct Details {
    pub hits: HitsDetails,
    pub chain: ChainDetails,
    pub align: AlignmentDetails,
}

/// Details about aligning a single read
#[derive(Default, Debug, Clone)]
pub struct AlignmentDetails {
    /// No. of times rescue by local alignment was attempted
    pub mate_rescue: usize,

    /// No. of computed alignments (get_alignment or rescue_mate)
    pub tried_alignment: usize,

    /// No. of gapped alignments computed (in get_alignment)
    pub gapped: usize,

    /// No. of anchors used in the alignment
    pub anchors: usize,

    /// No. of hash collisions
    pub collisions: usize,

    /// No. of best alignments with same score
    pub best_alignments: usize,

    /// No. of insertion candidates considered for duplications
    pub duplication_candidates: usize,

    /// No. of insertions re-interpreted as tandem duplications
    pub duplications: usize,

    /// No. of duplications with more than two copies
    pub multi_copy_duplications: usize,

    /// No. of extra copies over all duplications
    pub duplication_copies: usize,

    /// No. of indel groups replaced by a single indel
    pub collapsed_indel_groups: usize,

    /// No. of chains beside a primary that fit a variant pattern and were kept as candidates
    pub supplementary_candidates: usize,

    /// No. of candidates whose extension produced an alignment
    pub supplementary_extended: usize,

    /// No. of supplementary alignments reported
    pub supplementary: usize,

    pub time_extend: f64,

    pub time_extend_primary: f64,

    pub time_extend_supplementary: f64,
}

impl ops::AddAssign<AlignmentDetails> for AlignmentDetails {
    fn add_assign(&mut self, rhs: AlignmentDetails) {
        self.mate_rescue += rhs.mate_rescue;
        self.tried_alignment += rhs.tried_alignment;
        self.gapped += rhs.gapped;
        self.anchors += rhs.anchors;
        self.collisions += rhs.collisions;
        self.best_alignments += rhs.best_alignments;
        self.duplication_candidates += rhs.duplication_candidates;
        self.duplications += rhs.duplications;
        self.multi_copy_duplications += rhs.multi_copy_duplications;
        self.duplication_copies += rhs.duplication_copies;
        self.collapsed_indel_groups += rhs.collapsed_indel_groups;
        self.supplementary_candidates += rhs.supplementary_candidates;
        self.supplementary_extended += rhs.supplementary_extended;
        self.supplementary += rhs.supplementary;
        self.time_extend += rhs.time_extend;
        self.time_extend_primary += rhs.time_extend_primary;
        self.time_extend_supplementary += rhs.time_extend_supplementary;
    }
}

impl ops::AddAssign<Details> for Details {
    fn add_assign(&mut self, rhs: Details) {
        self.hits += rhs.hits;
        self.chain += rhs.chain;
        self.align += rhs.align;
    }
}

impl Details {
    pub fn new(hits_details: HitsDetails, chain_details: ChainDetails) -> Self {
        Details {
            hits: hits_details,
            chain: chain_details,
            align: AlignmentDetails::default(),
        }
    }
}
