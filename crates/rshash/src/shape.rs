//! Gapped k-mer shapes (port of `shape.hpp`).
//!
//! A shape is an integer bit mask: bit `i` (from the least significant bit)
//! says whether base `i` of the window is a "care" position. Because windows
//! store their first base in the lowest bits, the binary literal reads
//! *reversed* with respect to sequence order (irrelevant for palindromic
//! shapes).
//!
//! Several shapes are aligned in one common window of `L = K + 2·O` bases
//! around a contiguous *kernel* of `K` bases (the shortest of the shapes'
//! longest runs of ones), which starts at base `O` of the window. Minimisers
//! are computed on the kernel only, so every shape's care positions include
//! the kernel and the kernel is centred (strand-symmetric).
//!
//! # Strand semantics (upstream `Shapes64`, `align_shapes`)
//!
//! A shape describes care positions of the *query*, in query direction, and
//! the text is double-stranded. Each shape therefore has two *placements* in
//! the window, both with the start of their longest run on the kernel start:
//!
//! * **forward**: the shape itself, compared between the text window and the
//!   query window;
//! * **reverse**: the bit-reversed shape, compared between the text window
//!   and the *reverse complement* of the query window. Seen from the query
//!   this is the original shape again, matched against the text's other
//!   strand.
//!
//! A query window matches a text window if some placement of some shape
//! agrees on all its care positions and the placement's span lies within one
//! text sequence.

use crate::word::{mask128, pdep64};
use std::fmt;

/// Longest run of ones (`find_long_run`): the first (lowest-bit) run wins ties.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Run {
    pub start: u32,
    pub len: u32,
}

impl Run {
    pub fn end(&self) -> u32 {
        self.start + self.len
    }
}

pub fn find_long_run(shape: u64) -> Run {
    let mut best = Run { start: 64, len: 0 };
    let mut pos = 0u32;
    let mut x = shape;
    while x != 0 {
        let zeros = x.trailing_zeros();
        pos += zeros;
        x >>= zeros;
        let len = (!x).trailing_zeros();
        if len > best.len {
            best = Run { start: pos, len };
        }
        pos += len;
        x = if len >= 64 { 0 } else { x >> len };
    }
    best
}

/// Bit-reverse the `bit_width(x)` significant bits of `x` (`reverse_shape`).
pub fn reverse_shape(x: u64) -> u64 {
    assert!(x != 0);
    let len = 64 - x.leading_zeros();
    x.reverse_bits() >> (64 - len)
}

/// Whether the shape is a palindrome (`canonical_shape` in C++).
pub fn is_palindrome(x: u64) -> bool {
    x == 0 || x == reverse_shape(x)
}

/// Base-level shape to 2-bit-per-base mask (`compute_shape_mask`).
pub fn shape_mask(shape: u64) -> u128 {
    let lo = pdep64(shape & 0xFFFF_FFFF, 0x5555_5555_5555_5555);
    let hi = pdep64(shape >> 32, 0x5555_5555_5555_5555);
    let lo = lo | (lo << 1);
    let hi = hi | (hi << 1);
    (lo as u128) | ((hi as u128) << 64)
}

/// Largest supported shape / window length in bases.
pub const MAX_WINDOW: u32 = 63;
/// Largest supported number of care positions per shape (keys must fit in 64 bits
/// for windows of up to 32 bases; kept for all windows as in C++).
pub const MAX_WEIGHT: u32 = 32;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Shape {
    pub value: u64,
    /// Span in bases (`bit_width(value)`).
    pub length: u32,
    /// Number of care positions.
    pub weight: u32,
    /// Longest run of ones: the shape's candidate kernel.
    pub run: Run,
    /// Bases before the run (C++: `overlap_right`).
    pub overlap_right: u32,
    /// Bases after the run (C++: `overlap_left`).
    pub overlap_left: u32,
    /// 2-bit-per-base mask over the shape's own window.
    pub mask: u128,
    /// The same for the bit-reversed shape (`mask_rev`).
    pub mask_rev: u128,
    pub is_palindrome: bool,
}

#[derive(Debug, thiserror::Error, PartialEq, Eq)]
pub enum ShapeError {
    #[error("shape must be non-zero")]
    Zero,
    #[error("shape {0:#b}: length {1} exceeds the maximum of {MAX_WINDOW}")]
    TooLong(u64, u32),
    #[error("shape {0:#b}: weight {1} exceeds the maximum of {MAX_WEIGHT}")]
    TooHeavy(u64, u32),
    #[error("no shapes given")]
    Empty,
    #[error("aligned shapes window length {0} exceeds the maximum of {MAX_WINDOW}")]
    WindowTooLong(u32),
}

impl Shape {
    pub fn new(value: u64) -> Result<Self, ShapeError> {
        if value == 0 {
            return Err(ShapeError::Zero);
        }
        let length = 64 - value.leading_zeros();
        if length > MAX_WINDOW {
            return Err(ShapeError::TooLong(value, length));
        }
        let weight = value.count_ones();
        if weight > MAX_WEIGHT {
            return Err(ShapeError::TooHeavy(value, weight));
        }
        let run = find_long_run(value);
        Ok(Self {
            value,
            length,
            weight,
            run,
            overlap_right: run.start,
            overlap_left: length - run.end(),
            mask: shape_mask(value),
            mask_rev: shape_mask(reverse_shape(value)),
            is_palindrome: is_palindrome(value),
        })
    }

    /// Pretty string in sequence order (first base first), `1` = care, `0` = don't care.
    pub fn pattern(&self) -> String {
        (0..self.length).map(|i| if (self.value >> i) & 1 == 1 { '1' } else { '0' }).collect()
    }
}

/// A shape placed in the common window (forward and reverse placement).
///
/// All coordinates are bases of the *text* window; the reverse placement is
/// compared against the reverse complement of the query window, so in query
/// order it spans `[L - rev_end, L - rev_start)`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct AlignedShape {
    pub shape: Shape,
    /// First base of the forward placement's span (`w_dist_right`).
    pub start: u32,
    /// One past the last base of the forward placement's span.
    pub end: u32,
    /// 2-bit mask of the forward placement over the window (`w_mask`).
    pub w_mask: u128,
    /// First base of the reverse placement's span (`w_rev_dist_right`).
    pub rev_start: u32,
    /// One past the last base of the reverse placement's span.
    pub rev_end: u32,
    /// 2-bit mask of the reverse placement over the window (`w_mask_rev`).
    pub w_mask_rev: u128,
    /// Palindromic with its longest run equal to the kernel
    /// (`symmetric_placement`): both placements cover the same query bases and
    /// the reverse key is the reverse complement of the forward key, so one
    /// table of canonical keys serves both.
    pub symmetric: bool,
}

/// Number of placements per shape (forward, reverse).
pub const PLACEMENTS: u32 = 2;

/// Which placements lie within a query at each window (`ShapeBorders`).
///
/// A shape occurrence near a query end has no full window of `L` bases inside
/// the query, so queries are scanned as if padded by `pad_left` / `pad_right`
/// bases, and in each window only the placements lying within the query are
/// used. Window starts `ws` are in query coordinates and may be negative.
/// Placement `2i` is the forward and `2i + 1` the reverse placement of shape
/// `i`. The kernel lies within every placement, so it consists of query bases
/// in every window that has an active placement.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Borders {
    /// Window length `L`.
    pub window: i64,
    /// Offset of each placement from the window start, in query order.
    pub offset: Vec<i64>,
    /// Span of each placement.
    pub length: Vec<i64>,
    pub pad_left: i64,
    pub pad_right: i64,
    /// Bit mask of all placements.
    pub all: u32,
    /// All placements are active for `first_all <= ws <= n + last_all_minus_n`.
    first_all: i64,
    last_all_minus_n: i64,
}

impl Borders {
    fn from_placements(window: i64, offset: Vec<i64>, length: Vec<i64>) -> Self {
        let pad_left = offset.iter().copied().max().unwrap_or(0);
        let pad_right = offset.iter().zip(&length).map(|(o, l)| window - o - l).max().unwrap_or(0);
        let all = ((1u64 << offset.len()) - 1) as u32;
        let first_all = offset.iter().map(|o| -o).max().unwrap_or(0);
        let last_all_minus_n = offset.iter().zip(&length).map(|(o, l)| -l - o).min().unwrap_or(0);
        Self { window, offset, length, pad_left, pad_right, all, first_all, last_all_minus_n }
    }

    /// Contiguous k-mers: one placement covering the window, no padding.
    pub fn plain(k: u32) -> Self {
        Self::from_placements(k as i64, vec![0], vec![k as i64])
    }

    pub fn new(shapes: &Shapes) -> Self {
        let l = shapes.length as i64;
        let (mut offset, mut length) = (Vec::new(), Vec::new());
        for a in &shapes.shapes {
            offset.push(a.start as i64);
            length.push(a.shape.length as i64);
            offset.push(l - a.rev_end as i64);
            length.push(a.shape.length as i64);
        }
        Self::from_placements(l, offset, length)
    }

    /// Window starts (query coordinates) to scan for a query of `n` bases.
    #[inline]
    pub fn window_starts(&self, n: usize) -> std::ops::Range<i64> {
        -self.pad_left..(n as i64 + self.pad_right - self.window + 1).max(-self.pad_left)
    }

    /// Bit `s` is set iff placement `s` of the window starting at `ws` lies
    /// within a query of `n` bases.
    #[inline(always)]
    pub fn active(&self, ws: i64, n: usize) -> u32 {
        let n = n as i64;
        if ws >= self.first_all && ws <= n + self.last_all_minus_n {
            return self.all;
        }
        let mut mask = 0u32;
        for (s, (&o, &len)) in self.offset.iter().zip(&self.length).enumerate() {
            mask |= ((ws + o >= 0 && ws + o + len <= n) as u32) << s;
        }
        mask
    }

    /// Number of windows with at least one active placement (`no_windows`):
    /// the number of query units of a query of `n` bases.
    pub fn num_windows(&self, n: usize) -> u64 {
        let n = n as i64;
        let mut iv: Vec<(i64, i64)> =
            self.offset.iter().zip(&self.length).map(|(&o, &len)| (-o, n - len - o)).filter(|(a, b)| a <= b).collect();
        iv.sort_unstable();
        let (mut count, mut end) = (0i64, i64::MIN);
        for (a, b) in iv {
            if b > end {
                count += b - a.max(end.saturating_add(1)) + 1;
                end = b;
            }
        }
        count as u64
    }
}

/// A set of shapes aligned around a common kernel (`Shapes32`/`Shapes64`).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Shapes {
    pub shapes: Vec<AlignedShape>,
    /// Kernel length `K` (contiguous, used for minimisers).
    pub kernel_length: u32,
    /// Bases on each side of the kernel, `O`.
    pub overlap: u32,
    /// Window length `L = K + 2·O`.
    pub length: u32,
    /// 2-bit mask selecting the kernel within the window.
    pub kernel_mask: u128,
}

impl Shapes {
    pub fn new(values: &[u64]) -> Result<Self, ShapeError> {
        if values.is_empty() {
            return Err(ShapeError::Empty);
        }
        let shapes: Vec<Shape> = values.iter().map(|&v| Shape::new(v)).collect::<Result<_, _>>()?;
        let kernel_length = shapes.iter().map(|s| s.run.len).min().unwrap();
        // Both placements of every shape must fit into the window. Their runs
        // start at O, so the forward placement needs O >= overlap_right and
        // O + run + overlap_left <= K + 2·O, and the reverse placement the
        // same with left and right swapped (as upstream `shape64_create`).
        let overlap =
            shapes.iter().map(|s| s.overlap_right.max(s.overlap_left) + s.run.len - kernel_length).max().unwrap();
        let length = kernel_length + 2 * overlap;
        if length > MAX_WINDOW {
            return Err(ShapeError::WindowTooLong(length));
        }
        let shapes = shapes
            .into_iter()
            .map(|shape| {
                let start = overlap - shape.overlap_right;
                let rev_start = overlap - shape.overlap_left;
                AlignedShape {
                    shape,
                    start,
                    end: start + shape.length,
                    w_mask: shape.mask << (2 * start),
                    rev_start,
                    rev_end: rev_start + shape.length,
                    w_mask_rev: shape.mask_rev << (2 * rev_start),
                    symmetric: shape.is_palindrome && shape.run.len == kernel_length,
                }
            })
            .collect();
        Ok(Self { shapes, kernel_length, overlap, length, kernel_mask: mask128(2 * kernel_length) << (2 * overlap) })
    }

    pub fn values(&self) -> Vec<u64> {
        self.shapes.iter().map(|s| s.shape.value).collect()
    }
}

impl fmt::Display for Shapes {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        for s in &self.shapes {
            writeln!(
                f,
                "shape {} ({:#x}): weight {}, length {}, kernel run {}..{}, window span {}..{} (reverse {}..{}){}",
                s.shape.pattern(),
                s.shape.value,
                s.shape.weight,
                s.shape.length,
                s.shape.run.start,
                s.shape.run.end(),
                s.start,
                s.end,
                s.rev_start,
                s.rev_end,
                if s.symmetric {
                    ", symmetric"
                } else if s.shape.is_palindrome {
                    ", palindromic"
                } else {
                    ""
                }
            )?;
        }
        write!(f, "window length {}, kernel length {}, overlap {}", self.length, self.kernel_length, self.overlap)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn benchmark_shapes() {
        // 0x5FFFFFFD = 1011111...1101 (palindrome): run bits 2..29 (27 ones)
        let s = Shape::new(0x5FFF_FFFD).unwrap();
        assert!(s.is_palindrome);
        assert_eq!(s.run, Run { start: 2, len: 27 });
        assert_eq!((s.overlap_right, s.overlap_left, s.length, s.weight), (2, 2, 31, 29));
        let w = Shapes::new(&[0x5FFF_FFFD]).unwrap();
        assert_eq!((w.kernel_length, w.overlap, w.length), (27, 2, 31));

        // 0x7FFFFFF9 (benchmark_rshash.sh): run bits 3..31, not a palindrome
        let s = Shape::new(0x7FFF_FFF9).unwrap();
        assert!(!s.is_palindrome);
        assert_eq!(s.run, Run { start: 3, len: 28 });
        assert_eq!((s.overlap_right, s.overlap_left), (3, 0));
        let w = Shapes::new(&[0x7FFF_FFF9]).unwrap();
        assert_eq!((w.kernel_length, w.overlap, w.length), (28, 3, 34));
        let a = w.shapes[0];
        assert_eq!((a.start, a.end), (0, 31));
    }

    #[test]
    fn multi_shape_alignment() {
        // runs of different lengths: the longer run must still fit
        let w = Shapes::new(&[0b1011111101, 0b111111111111]).unwrap();
        assert_eq!(w.kernel_length, 6);
        for s in &w.shapes {
            assert!(s.end <= w.length && s.rev_end <= w.length);
            // kernel inside care positions of both placements
            assert_eq!(s.w_mask & w.kernel_mask, w.kernel_mask);
            assert_eq!(s.w_mask_rev & w.kernel_mask, w.kernel_mask);
        }
        // upstream's example for the overlap: {0b111111, 0b1111111101} gives O=4, L=14
        let w = Shapes::new(&[0b111111, 0b1111111101]).unwrap();
        assert_eq!((w.kernel_length, w.overlap, w.length), (6, 4, 14));
    }

    #[test]
    fn placements_and_borders() {
        // 0b1011 = care bases 0, 1, 3 ("##-#"), run 0..2, overlap_left 2
        let w = Shapes::new(&[0b1011]).unwrap();
        assert_eq!((w.kernel_length, w.overlap, w.length), (2, 2, 6));
        let a = w.shapes[0];
        assert_eq!((a.start, a.end), (2, 6));
        assert_eq!((a.rev_start, a.rev_end), (0, 4));
        assert_eq!(a.w_mask, shape_mask(0b1011) << 4);
        assert_eq!(a.w_mask_rev, shape_mask(0b1101));
        assert!(!a.symmetric);
        let b = Borders::new(&w);
        // in query order both placements start 2 bases into the window
        assert_eq!(b.offset, vec![2, 2]);
        assert_eq!((b.pad_left, b.pad_right), (2, 0));
        // a query of exactly the shape's length has one window, at -2
        assert_eq!(b.num_windows(4), 1);
        assert_eq!(b.window_starts(4).collect::<Vec<_>>(), vec![-2]);
        assert_eq!(b.active(-2, 4), 0b11);
        assert_eq!(b.num_windows(3), 0);
        assert_eq!(b.num_windows(10), 7);

        // palindromes with their run equal to the kernel are symmetric, also
        // when the run is not centred in the shape (tied runs: 15855)
        assert!(Shapes::new(&[0x5FFF_FFFD]).unwrap().shapes[0].symmetric);
        let w = Shapes::new(&[15855]).unwrap();
        assert!(w.shapes[0].symmetric);
        let b = Borders::new(&w);
        assert_eq!(b.offset[0], b.offset[1]);

        // two shapes of different spans: windows at the ends have only some placements
        let w = Shapes::new(&[0b111111, 0b1111111101]).unwrap();
        let b = Borders::new(&w);
        let n = 30usize;
        let mut count = 0;
        for ws in b.window_starts(n) {
            let act = b.active(ws, n);
            for s in 0..4 {
                let inside = ws + b.offset[s] >= 0 && ws + b.offset[s] + b.length[s] <= n as i64;
                assert_eq!((act >> s) & 1 == 1, inside);
            }
            count += (act != 0) as u64;
        }
        assert_eq!(count, b.num_windows(n));
        assert_eq!(Borders::plain(5).num_windows(9), 5);
        assert_eq!(Borders::plain(5).num_windows(4), 0);
    }

    #[test]
    fn masks_and_reverse() {
        assert_eq!(shape_mask(0b101), 0b110011);
        assert_eq!(reverse_shape(0b1101), 0b1011);
        assert!(is_palindrome(0b1011101));
        let long = (1u64 << 62) | 0x3FFF_FFFF;
        let s = Shape::new(long).unwrap();
        assert_eq!(s.length, 63);
        assert_eq!(s.mask >> 124, 0b11);
        assert!(Shape::new(u64::MAX >> 1).is_err()); // weight 63
    }
}
