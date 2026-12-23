use std::fmt::{Debug, Display, Formatter};
use std::str::FromStr;

#[derive(Debug, PartialEq, Eq, Clone, Copy)]
pub enum CigarOperation {
    Match = 0,
    Insertion = 1,
    Deletion = 2,
    Skip = 3, // N
    Softclip = 4,
    Hardclip = 5,
    Pad = 6,
    Eq = 7,
    X = 8,
}

impl TryFrom<u8> for CigarOperation {
    type Error = ();
    fn try_from(value: u8) -> Result<CigarOperation, ()> {
        let value = value & 0xf;
        if value > 8 {
            return Err(());
        }
        unsafe { std::mem::transmute(value & 0xf) }
    }
}

impl Display for CigarOperation {
    fn fmt(&self, f: &mut Formatter<'_>) -> std::fmt::Result {
        let ch = match self {
            CigarOperation::Match => 'M',
            CigarOperation::Insertion => 'I',
            CigarOperation::Deletion => 'D',
            CigarOperation::Skip => 'N',
            CigarOperation::Softclip => 'S',
            CigarOperation::Hardclip => 'H',
            CigarOperation::Pad => 'P',
            CigarOperation::Eq => '=',
            CigarOperation::X => 'X',
        };
        write!(f, "{}", ch)
    }
}

impl CigarOperation {
    fn from_char(ch: char) -> Result<Self, ()> {
        Ok(match ch {
            'M' => CigarOperation::Match,
            'I' => CigarOperation::Insertion,
            'D' => CigarOperation::Deletion,
            'N' => CigarOperation::Skip,
            'S' => CigarOperation::Softclip,
            'H' => CigarOperation::Hardclip,
            'P' => CigarOperation::Pad,
            '=' => CigarOperation::Eq,
            'X' => CigarOperation::X,
            _ => return Err(()),
        })
    }
}

/// Returns how many query and how many reference bases an operation of this length covers.
pub fn query_ref_len(op: CigarOperation, len: usize) -> (usize, usize) {
    match op {
        CigarOperation::Match | CigarOperation::Eq | CigarOperation::X => (len, len),
        CigarOperation::Insertion | CigarOperation::Softclip => (len, 0),
        CigarOperation::Deletion | CigarOperation::Skip => (0, len),
        CigarOperation::Hardclip | CigarOperation::Pad => (0, 0),
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct OpLen {
    pub op: CigarOperation,
    pub len: usize,
}

impl TryFrom<u32> for OpLen {
    type Error = ();
    fn try_from(value: u32) -> Result<Self, ()> {
        let len = (value >> 4) as usize;
        let op = CigarOperation::try_from((value & 0xf) as u8)?;
        Ok(OpLen { len, op })
    }
}

#[derive(Default, Clone, PartialEq, Eq)]
pub struct Cigar {
    ops: Vec<OpLen>,
}

impl Cigar {
    pub fn new() -> Self {
        Cigar { ops: vec![] }
    }

    pub fn with_capacity(hint: usize) -> Self {
        Cigar {
            ops: Vec::with_capacity(hint),
        }
    }

    pub fn is_empty(&self) -> bool {
        self.ops.is_empty()
    }

    pub fn len(&self) -> usize {
        self.ops.len()
    }

    pub fn ops(&self) -> &[OpLen] {
        &self.ops
    }

    pub fn push(&mut self, op: CigarOperation, len: usize) {
        if len == 0 {
            return;
        }
        if self.ops.is_empty() || self.ops.last().unwrap().op != op {
            self.ops.push(OpLen { op, len });
        } else {
            self.ops.last_mut().unwrap().len += len;
        }
    }

    pub fn push_unnormalized(&mut self, op: CigarOperation, len: usize) {
        self.ops.push(OpLen { op, len });
    }

    /// Pushes one `=` or `X` per base of two sequences of equal length.
    pub fn push_comparison(&mut self, reference: &[u8], query: &[u8]) {
        debug_assert_eq!(reference.len(), query.len());

        for i in 0..reference.len() {
            if query[i] == reference[i] {
                self.push(CigarOperation::Eq, 1);
            } else {
                self.push(CigarOperation::X, 1);
            }
        }
    }

    pub fn first(&self) -> Option<OpLen> {
        self.ops.first().copied()
    }

    pub fn last(&self) -> Option<OpLen> {
        self.ops.last().copied()
    }

    pub fn pop_front(&mut self) -> Option<OpLen> {
        if self.ops.is_empty() {
            None
        } else {
            Some(self.ops.remove(0))
        }
    }

    pub fn pop(&mut self) -> Option<OpLen> {
        self.ops.pop()
    }

    /// Removes a leading deletion, if there is one, and returns the number of
    /// reference bases it covered.
    pub fn trim_leading_deletion(&mut self) -> usize {
        if let Some(OpLen {
            op: CigarOperation::Deletion,
            len,
        }) = self.first()
        {
            self.pop_front();
            len
        } else {
            0
        }
    }

    /// Removes a trailing deletion, if there is one, and returns the number of
    /// reference bases it covered.
    pub fn trim_trailing_deletion(&mut self) -> usize {
        if let Some(OpLen {
            op: CigarOperation::Deletion,
            len,
        }) = self.last()
        {
            self.pop();
            len
        } else {
            0
        }
    }

    /// Return a new Cigar that uses M operations instead of =/X
    pub fn with_m(&self) -> Self {
        let mut cigar = Cigar::new();
        for oplen in &self.ops {
            cigar.push(
                match oplen.op {
                    CigarOperation::Eq | CigarOperation::X => CigarOperation::Match,
                    op => op,
                },
                oplen.len,
            );
        }
        cigar
    }

    pub fn reversed(&self) -> Self {
        Cigar {
            ops: self.ops.iter().copied().rev().collect(),
        }
    }

    pub fn reverse(&mut self) {
        self.ops.reverse();
    }

    pub fn extend(&mut self, other: &Cigar) {
        self.extend_from_slice(&other.ops);
    }

    pub fn extend_from_slice(&mut self, ops: &[OpLen]) {
        let Some((first, rest)) = ops.split_first() else {
            return;
        };
        self.push(first.op, first.len);
        self.ops.extend_from_slice(rest);
    }

    /// Return edit distance. Assumes =/X is used - M operations are not counted!
    pub fn edit_distance(&self) -> usize {
        let mut dist = 0;
        for op_len in &self.ops {
            match op_len.op {
                CigarOperation::X | CigarOperation::Insertion | CigarOperation::Deletion => {
                    dist += op_len.len;
                }
                _ => {}
            }
        }
        dist
    }

    /// Bases matched exactly, zero for a CIGAR written with `M`.
    pub fn matches(&self) -> usize {
        self.ops
            .iter()
            .filter(|op_len| op_len.op == CigarOperation::Eq)
            .map(|op_len| op_len.len)
            .sum()
    }

    /// Returns the number of alignment columns, that is, of all =, X, M, I and D
    /// operations (soft and hard clips are not counted)
    pub fn alignment_columns(&self) -> usize {
        self.ops
            .iter()
            .filter(|op_len| {
                matches!(
                    op_len.op,
                    CigarOperation::Eq
                        | CigarOperation::X
                        | CigarOperation::Match
                        | CigarOperation::Insertion
                        | CigarOperation::Deletion
                )
            })
            .map(|op_len| op_len.len)
            .sum()
    }

    /// Returns the two halves of the CIGAR on either side of `bound`, a reference offset
    /// counted from the start of the CIGAR.
    pub fn split_at(&self, bound: usize) -> (Cigar, Cigar) {
        let mut before = Cigar::new();
        let mut after = Cigar::new();
        let mut consumed = 0;

        for OpLen { op, len } in self.iter() {
            let (_, ref_len) = query_ref_len(op, len);
            if ref_len == 0 {
                if after.is_empty() {
                    before.push(op, len);
                } else {
                    after.push(op, len);
                }
                continue;
            }
            // Split the operation between the two halves
            let taken = len.min(bound.saturating_sub(consumed));
            before.push(op, taken);
            after.push(op, len - taken);
            consumed += len;
        }

        (before, after)
    }

    /// Returns the CIGAR cut into consecutive pieces spanning the reference
    /// `lengths`, the remainder last. CIGARs are empty where the lengths reach
    /// past the end.
    pub fn split_into(&self, lengths: &[usize]) -> Vec<Cigar> {
        let mut pieces = Vec::with_capacity(lengths.len() + 1);
        let mut rest = self.clone();

        for &length in lengths {
            let (piece, remainder) = rest.split_at(length);
            pieces.push(piece);
            rest = remainder;
        }
        pieces.push(rest);

        pieces
    }

    /// Iterate over the operations and their lengths.
    pub fn iter(&self) -> impl ExactSizeIterator<Item = OpLen> {
        self.ops.iter().copied()
    }

    /// Return a new Cigar that uses = and X operations instead of M
    pub fn with_eqx(&self, query: &[u8], refseq: &[u8]) -> Cigar {
        let mut cigar = Cigar::new();
        let mut q_i = 0;
        let mut r_i = 0;
        for oplen in &self.ops {
            let (op, len) = (oplen.op, oplen.len);
            match op {
                CigarOperation::Match => {
                    cigar.push_comparison(&refseq[r_i..r_i + len], &query[q_i..q_i + len]);
                    q_i += len;
                    r_i += len;
                }
                CigarOperation::Insertion | CigarOperation::Softclip => {
                    cigar.push(op, len);
                    q_i += len;
                }
                CigarOperation::Deletion | CigarOperation::Skip => {
                    cigar.push(op, len);
                    r_i += len;
                }
                CigarOperation::Hardclip | CigarOperation::Pad => {
                    cigar.push(op, len);
                }
                CigarOperation::Eq | CigarOperation::X => {
                    cigar.push(op, len);
                    r_i += len;
                    q_i += len;
                }
            }
        }

        cigar
    }
}

impl Display for Cigar {
    fn fmt(&self, f: &mut Formatter<'_>) -> std::fmt::Result {
        for op_len in &self.ops {
            write!(f, "{}{}", op_len.len, op_len.op)?;
        }
        Ok(())
    }
}

impl Debug for Cigar {
    fn fmt(&self, f: &mut Formatter<'_>) -> std::fmt::Result {
        Display::fmt(self, f)
    }
}

impl FromStr for Cigar {
    type Err = ();

    /// parses ([0-9]*[MIDNSHP=X])*
    fn from_str(s: &str) -> Result<Self, Self::Err> {
        let mut cigar = Cigar::new();
        let mut number = None;
        for ch in s.chars() {
            match ch {
                ' ' => {}
                ch if ch.is_ascii_digit() => {
                    let val = ch as usize - '0' as usize;
                    if let Some(n) = number {
                        number = Some(n * 10 + val)
                    } else {
                        number = Some(val)
                    }
                }
                ch => {
                    if let Ok(op) = CigarOperation::from_char(ch) {
                        cigar.push(op, number.unwrap_or(1));
                        number = None;
                    } else {
                        return Err(());
                    }
                }
            }
        }
        Ok(cigar)
    }
}

impl TryFrom<&[u32]> for Cigar {
    type Error = ();
    fn try_from(encoded: &[u32]) -> Result<Self, ()> {
        let ops: Result<Vec<_>, _> = encoded.iter().map(|ol| OpLen::try_from(*ol)).collect();
        Ok(Cigar { ops: ops? })
    }
}

#[cfg(test)]
mod test {
    use super::{Cigar, CigarOperation, OpLen};
    use std::str::FromStr;

    #[test]
    fn matches_and_alignment_columns_ignore_soft_clips() {
        let cigar = Cigar::from_str("3S10=1X8=1I6=1D11=2S").unwrap();
        assert_eq!(cigar.matches(), 35);
        assert_eq!(cigar.alignment_columns(), 38);
    }

    #[test]
    fn is_empty() {
        assert!(Cigar::default().is_empty());
        assert!(Cigar::new().is_empty());
    }

    #[test]
    fn not_empty() {
        let mut cigar = Cigar::new();
        cigar.push(CigarOperation::Eq, 1);
        assert!(!cigar.is_empty());
    }

    #[test]
    #[rustfmt::skip]
    fn iter_yields_operations_and_lengths() {
        let cigar = Cigar::from_str("10=2X3D5=").unwrap();
        assert_eq!(
            cigar.iter().collect::<Vec<_>>(),
            vec![
                OpLen{op: CigarOperation::Eq, len: 10},
                OpLen{op: CigarOperation::X, len: 2},
                OpLen{op: CigarOperation::Deletion, len: 3},
                OpLen{op: CigarOperation::Eq, len: 5},
            ]
        );
    }

    #[test]
    fn construct() {
        let cigar = Cigar::new();
        assert_eq!(cigar.to_string(), "");

        let mut cigar = Cigar::new();
        cigar.push(CigarOperation::Match, 1);
        assert_eq!(cigar.to_string(), "1M");

        cigar.push(CigarOperation::Match, 1);
        assert_eq!(cigar.to_string(), "2M");

        cigar.push(CigarOperation::Insertion, 3);
        assert_eq!(cigar.to_string(), "2M3I");
        /*
        uint32_t ops[4] = {
            3 << 4 | CIGAR_MATCH,
            5 << 4 | CIGAR_X,
            7 << 4 | CIGAR_INS,
            13 << 4 | CIGAR_DEL
        };
        Cigar c2{ops, 4};
        CHECK(c2.m_ops.size() == 4);
        CHECK(c2.to_string() == "3M5X7I13D");
        */
    }

    #[test]
    fn parse_cigar() {
        assert!("".parse::<Cigar>().unwrap().is_empty());
        assert_eq!("1M".parse::<Cigar>().unwrap().to_string(), "1M");
        assert_eq!("2M".parse::<Cigar>().unwrap().to_string(), "2M");
        assert_eq!("11M".parse::<Cigar>().unwrap().to_string(), "11M");
        assert_eq!(
            "10M2I1D99=1X4P5S".parse::<Cigar>().unwrap().to_string(),
            "10M2I1D99=1X4P5S"
        );
        // Not standard, only for convenience
        assert_eq!("M".parse::<Cigar>().unwrap().to_string(), "1M");
        assert_eq!("M M".parse::<Cigar>().unwrap().to_string(), "2M");
        assert_eq!("MMII".parse::<Cigar>().unwrap().to_string(), "2M2I");
        assert_eq!("M 2M X".parse::<Cigar>().unwrap().to_string(), "3M1X");
        assert_eq!("1M 2D 1M".parse::<Cigar>().unwrap().to_string(), "1M2D1M");
    }

    /*
    #[test]
    fn convert_m_to_eqx() {
        let cigar = Cigar::from_str("1M").unwrap();
        assert_eq!(cigar.to_eqx("A", "A").to_string(), "1=");
        assert_eq!(cigar.to_eqx("A", "G").to_string(), "1X");

        let cigar = Cigar::from_str("3M").unwrap();
        assert_eq!(cigar.to_eqx("AAA", "AAA").to_string(), "3=");
        assert_eq!(cigar.to_eqx("AAA", "ATA").to_string(), "1=1X1=");
        assert_eq!(cigar.to_eqx("AAA", "ATT").to_string(), "1=2X");

        let cigar = Cigar::from_str("2M 1D 4M 1I 3M");
        assert_eq!(cigar.to_eqx("ACTTTGCATT", "ACGTATGAAA").to_string(), "2=1D1=1X2=1I1=2X");
    }*/

    #[test]
    fn convert_eqx_to_m() {
        assert!(Cigar::from_str("").unwrap().with_m().is_empty());
        assert_eq!(Cigar::from_str("5=").unwrap().with_m().to_string(), "5M");
        assert_eq!(
            Cigar::from_str("5S3=1X2=4S").unwrap().with_m().to_string(),
            "5S6M4S"
        );
    }

    #[test]
    fn reverse() {
        let c = Cigar::from_str("3=1X4D5I7=").unwrap();
        assert_eq!(c.reversed(), Cigar::from_str("7=5I4D1X3=").unwrap());
    }
    /*
    TEST_CASE("concatenate Cigar") {
        Cigar c{"3M"};
        c += Cigar{"2M1X"};
        CHECK(c.to_string() == "5M1X");
    }

    TEST_CASE("edit distance") {
        CHECK(Cigar("3=1X4D5I7=").edit_distance() == 10);
    }
    */

    #[test]
    fn split_into_lengths() {
        let cigars = "20=".parse::<Cigar>().unwrap().split_into(&[5, 10]);
        assert_eq!(cigars.len(), 3);
        assert_eq!(cigars[0].to_string(), "5=");
        assert_eq!(cigars[1].to_string(), "10=");
        assert_eq!(cigars[2].to_string(), "5=");

        let cigars = "10=5I10=".parse::<Cigar>().unwrap().split_into(&[10]);
        assert_eq!(cigars[0].to_string(), "10=5I");
        assert_eq!(cigars[1].to_string(), "10=");

        let cigars = "10=".parse::<Cigar>().unwrap().split_into(&[10, 10]);
        assert_eq!(cigars.len(), 3);
        assert!(cigars[1].is_empty());
        assert!(cigars[2].is_empty());
    }
}
