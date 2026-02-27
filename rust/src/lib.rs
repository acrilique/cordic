// Copyright 2025 Lluc Simó Margalef lluc.simo@protonmail.com
//
// Permission is hereby granted, free of charge, to any person obtaining a copy
// of this software and associated documentation files (the "Software"), to deal
// in the Software without restriction, including without limitation the rights
// to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
// copies of the Software, and to permit persons to whom the Software is
// furnished to do so, subject to the following conditions:
//
// The above copyright notice and this permission notice shall be included in all
// copies or substantial portions of the Software.
//
// THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
// IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
// FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
// AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
// LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
// OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
// SOFTWARE.

use std::f64::consts::PI;
use std::fmt;
use trig_const::{atan, sqrt};

// ---------------------------------------------------------------------------
// Compile-time table generation
// ---------------------------------------------------------------------------

/// Compute arctan lookup table at compile time.
///
/// Each entry is `atan(2^(-i))` in Binary Angle Measurement System (BAMS).
/// Scaling: full circle = 2^bits.
const fn compute_atan_table<const N: usize>(bits: u32) -> [i64; N] {
    let scale = (1u64 << bits) as f64;
    let mut table = [0i64; N];
    let mut i = 0;
    while i < N {
        let x = 1.0 / ((1u64 << i) as f64);
        table[i] = (atan(x) / (2.0 * PI) * scale) as i64;
        i += 1;
    }
    table
}

/// Compute inverse gain (K) lookup table at compile time.
///
/// K(n) = product(i=0..n-1) of 1/sqrt(1 + 2^(-2i))
/// Represented as fixed-point with `frac_bits` fractional bits.
const fn compute_gain_table<const N: usize>(frac_bits: u32) -> [i64; N] {
    let scale = (1u64 << frac_bits) as f64;
    let mut table = [0i64; N];
    let mut k = 1.0_f64;
    table[0] = (k * scale) as i64;
    let mut i = 0;
    while i < N - 1 {
        let factor = 1.0 / sqrt(1.0 + 1.0 / ((1u64 << (2 * i)) as f64));
        k *= factor;
        table[i + 1] = (k * scale) as i64;
        i += 1;
    }
    table
}

const fn narrow_i64_to_i32<const N: usize>(src: [i64; N]) -> [i32; N] {
    let mut out = [0i32; N];
    let mut i = 0;
    while i < N { out[i] = src[i] as i32; i += 1; }
    out
}

const fn narrow_i64_to_i16<const N: usize>(src: [i64; N]) -> [i16; N] {
    let mut out = [0i16; N];
    let mut i = 0;
    while i < N { out[i] = src[i] as i16; i += 1; }
    out
}

// i32 tables: 30 iterations, BAMS over 32 bits, gain in Q30
const ATAN_TABLE_I32: [i32; 30] = narrow_i64_to_i32(compute_atan_table::<30>(32));
const GAIN_TABLE_I32: [i32; 31] = narrow_i64_to_i32(compute_gain_table::<31>(30));

// i16 tables: 14 iterations, BAMS over 16 bits, gain in Q14
const ATAN_TABLE_I16: [i16; 14] = narrow_i64_to_i16(compute_atan_table::<14>(16));
const GAIN_TABLE_I16: [i16; 15] = narrow_i64_to_i16(compute_gain_table::<15>(14));

// ---------------------------------------------------------------------------
// Public API types
// ---------------------------------------------------------------------------

/// CORDIC operation mode.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CordicMode {
    /// Rotate vector (x, y) by angle z.
    Rotate,
    /// Vectorize: drive y to zero, accumulating angle in z.
    Vectorize,
}

/// Errors returned by the CORDIC algorithm.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CordicError {
    /// Requested more iterations than supported for this type.
    InvalidIterations {
        requested: usize,
        max: usize,
    },
}

impl fmt::Display for CordicError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            CordicError::InvalidIterations { requested, max } => {
                write!(f, "invalid iterations: {requested} (max {max})")
            }
        }
    }
}

impl std::error::Error for CordicError {}

// ---------------------------------------------------------------------------
// CordicInt trait (sealed)
// ---------------------------------------------------------------------------

mod sealed {
    pub trait Sealed {}
    impl Sealed for i16 {}
    impl Sealed for i32 {}
}

/// Trait for integer types that can be used with the CORDIC algorithm.
///
/// Sealed — only implemented for `i16` and `i32`.
pub trait CordicInt: sealed::Sealed + Sized + Copy {
    /// Maximum number of useful iterations for this type.
    const MAX_ITERATIONS: usize;

    /// Arctan lookup table in BAMS for this bit width.
    fn atan_table() -> &'static [Self];

    /// Inverse gain lookup table (indexed by iteration count).
    fn gain_table() -> &'static [Self];

    /// Number of fractional bits in the gain table.
    const GAIN_FRAC_BITS: u32;

    /// Division by 2^i, rounding toward zero (avoids -1 >> n == -1 drift).
    fn shift_div(self, i: u32) -> Self;

    /// Widening multiply followed by right-shift: `(self * rhs) >> shift`,
    /// computed in a wider type to avoid overflow.
    fn widen_mul_shr(self, rhs: Self, shift: u32) -> Self;

    fn is_negative(self) -> bool;

    fn zero() -> Self;

    fn wrapping_add(self, rhs: Self) -> Self;
    fn wrapping_sub(self, rhs: Self) -> Self;
}

impl CordicInt for i32 {
    const MAX_ITERATIONS: usize = 30;
    const GAIN_FRAC_BITS: u32 = 30;

    fn atan_table() -> &'static [i32] { &ATAN_TABLE_I32 }
    fn gain_table() -> &'static [i32] { &GAIN_TABLE_I32 }

    #[inline]
    fn shift_div(self, i: u32) -> Self { self / (1i32 << i) }

    #[inline]
    fn widen_mul_shr(self, rhs: Self, shift: u32) -> Self {
        ((self as i64 * rhs as i64) >> shift) as i32
    }

    #[inline] fn is_negative(self) -> bool { self < 0 }
    #[inline] fn zero() -> Self { 0 }
    #[inline] fn wrapping_add(self, rhs: Self) -> Self { i32::wrapping_add(self, rhs) }
    #[inline] fn wrapping_sub(self, rhs: Self) -> Self { i32::wrapping_sub(self, rhs) }
}

impl CordicInt for i16 {
    const MAX_ITERATIONS: usize = 14;
    const GAIN_FRAC_BITS: u32 = 14;

    fn atan_table() -> &'static [i16] { &ATAN_TABLE_I16 }
    fn gain_table() -> &'static [i16] { &GAIN_TABLE_I16 }

    #[inline]
    fn shift_div(self, i: u32) -> Self { self / (1i16 << i) }

    #[inline]
    fn widen_mul_shr(self, rhs: Self, shift: u32) -> Self {
        ((self as i32 * rhs as i32) >> shift) as i16
    }

    #[inline] fn is_negative(self) -> bool { self < 0 }
    #[inline] fn zero() -> Self { 0 }
    #[inline] fn wrapping_add(self, rhs: Self) -> Self { i16::wrapping_add(self, rhs) }
    #[inline] fn wrapping_sub(self, rhs: Self) -> Self { i16::wrapping_sub(self, rhs) }
}

// ---------------------------------------------------------------------------
// CORDIC algorithm
// ---------------------------------------------------------------------------

/// Apply inverse gain correction to x and y.
fn apply_gain<T: CordicInt + 'static>(x: T, y: T, iterations: usize) -> (T, T) {
    let k = T::gain_table()[iterations];
    (
        x.widen_mul_shr(k, T::GAIN_FRAC_BITS),
        y.widen_mul_shr(k, T::GAIN_FRAC_BITS),
    )
}

/// Run the CORDIC algorithm.
///
/// # Arguments
/// - `mode`: [`CordicMode::Rotate`] to rotate vector (x,y) by angle z,
///           [`CordicMode::Vectorize`] to drive y→0 accumulating angle in z.
/// - `iterations`: Number of iterations (max depends on type).
/// - `x`, `y`: Vector coordinates (arbitrary fixed-point scale, must match).
/// - `z`: Angle in BAMS. Full circle = 2^(type bits), e.g. for `i32`:
///   `0` = 0°, `i32::MAX` ≈ +180°, `i32::MIN` ≈ −180°.
///
/// # Returns
/// `(x, y, z)` result tuple, or [`CordicError`] if iterations is out of range.
pub fn cordic<T: CordicInt + 'static>(
    mode: CordicMode,
    iterations: usize,
    x: T,
    y: T,
    z: T,
) -> Result<(T, T, T), CordicError> {
    if iterations > T::MAX_ITERATIONS {
        return Err(CordicError::InvalidIterations {
            requested: iterations,
            max: T::MAX_ITERATIONS,
        });
    }

    let atan = T::atan_table();

    // Gain correction: pre-scale for Rotate to avoid overflow
    let (mut x, mut y) = match mode {
        CordicMode::Rotate => apply_gain(x, y, iterations),
        CordicMode::Vectorize => (x, y),
    };
    let mut z = z;

    for i in 0..iterations {
        let x_shifted = x.shift_div(i as u32);
        let y_shifted = y.shift_div(i as u32);

        let (x_new, y_new, z_new) = match mode {
            CordicMode::Rotate => {
                if z.is_negative() {
                    (
                        x.wrapping_add(y_shifted),
                        y.wrapping_sub(x_shifted),
                        z.wrapping_add(atan[i]),
                    )
                } else {
                    (
                        x.wrapping_sub(y_shifted),
                        y.wrapping_add(x_shifted),
                        z.wrapping_sub(atan[i]),
                    )
                }
            }
            CordicMode::Vectorize => {
                if y.is_negative() {
                    (
                        x.wrapping_sub(y_shifted),
                        y.wrapping_add(x_shifted),
                        z.wrapping_sub(atan[i]),
                    )
                } else {
                    (
                        x.wrapping_add(y_shifted),
                        y.wrapping_sub(x_shifted),
                        z.wrapping_add(atan[i]),
                    )
                }
            }
        };

        x = x_new;
        y = y_new;
        z = z_new;
    }

    // Gain correction: post-scale for Vectorize to maintain precision
    if mode == CordicMode::Vectorize {
        let (xc, yc) = apply_gain(x, y, iterations);
        x = xc;
        y = yc;
    }

    Ok((x, y, z))
}

#[cfg(test)]
mod tests {
    use super::*;

    // -----------------------------------------------------------------------
    // Table verification against C implementation
    // -----------------------------------------------------------------------

    const C_ATAN_TABLE: [i32; 30] = [
        0x20000000, 0x12E4051D, 0x09FB385B, 0x051111D4,
        0x028B0D43, 0x0145D7E1, 0x00A2F61E, 0x00517C55,
        0x0028BE53, 0x00145F2E, 0x000A2F98, 0x000517CC,
        0x00028BE6, 0x000145F3, 0x0000A2F9, 0x0000517C,
        0x000028BE, 0x0000145F, 0x00000A2F, 0x00000517,
        0x0000028B, 0x00000145, 0x000000A2, 0x00000051,
        0x00000028, 0x00000014, 0x0000000A, 0x00000005,
        0x00000002, 0x00000001,
    ];

    const C_K_TABLE: [i32; 31] = [
        0x40000000, 0x2d413ccc, 0x287a26c4, 0x2744c374,
        0x26f72283, 0x26e3b583, 0x26ded9f5, 0x26dda30d,
        0x26dd5552, 0x26dd41e4, 0x26dd3d08, 0x26dd3bd1,
        0x26dd3b83, 0x26dd3b70, 0x26dd3b6b, 0x26dd3b6a,
        0x26dd3b6a, 0x26dd3b6a, 0x26dd3b6a, 0x26dd3b6a,
        0x26dd3b6a, 0x26dd3b6a, 0x26dd3b6a, 0x26dd3b6a,
        0x26dd3b6a, 0x26dd3b6a, 0x26dd3b6a, 0x26dd3b6a,
        0x26dd3b6a, 0x26dd3b6a, 0x26dd3b6a,
    ];

    #[test]
    fn atan_table_matches_c() {
        for i in 0..30 {
            let rust_val = ATAN_TABLE_I32[i];
            let c_val = C_ATAN_TABLE[i];
            assert_eq!(
                rust_val, c_val,
                "atan mismatch at {i}: rust=0x{rust_val:08X}, c=0x{c_val:08X}"
            );
        }
    }

    #[test]
    fn gain_table_matches_c() {
        for i in 0..31 {
            let rust_val = GAIN_TABLE_I32[i];
            let c_val = C_K_TABLE[i];
            assert_eq!(
                rust_val, c_val,
                "gain mismatch at {i}: rust=0x{rust_val:08X}, c=0x{c_val:08X}"
            );
        }
    }

    // -----------------------------------------------------------------------
    // Algorithm tests (i32)
    // -----------------------------------------------------------------------

    /// BAMS conversion helpers for tests
    const BAMS_PER_DEGREE: f64 = 4294967296.0 / 360.0;
    const XY_SCALE: f64 = 65536.0;

    fn degrees_to_bams(deg: f64) -> i32 { (deg * BAMS_PER_DEGREE) as i32 }
    fn bams_to_degrees(bams: i32) -> f64 { bams as f64 / BAMS_PER_DEGREE }

    #[test]
    fn rotate_45_degrees() {
        let x = (1.0 * XY_SCALE) as i32;
        let y = 0i32;
        let z = degrees_to_bams(45.0);

        let (xo, yo, zo) = cordic(CordicMode::Rotate, 30, x, y, z).unwrap();

        let xf = xo as f64 / XY_SCALE;
        let yf = yo as f64 / XY_SCALE;
        let zf = bams_to_degrees(zo);

        // cos(45°) ≈ sin(45°) ≈ 0.7071
        assert!((xf - 0.7071).abs() < 0.01, "x={xf}");
        assert!((yf - 0.7071).abs() < 0.01, "y={yf}");
        assert!(zf.abs() < 0.01, "z={zf}");
    }

    #[test]
    fn rotate_90_degrees() {
        let x = (1.0 * XY_SCALE) as i32;
        let y = 0i32;
        let z = degrees_to_bams(90.0);

        let (xo, yo, _) = cordic(CordicMode::Rotate, 30, x, y, z).unwrap();

        let xf = xo as f64 / XY_SCALE;
        let yf = yo as f64 / XY_SCALE;

        assert!(xf.abs() < 0.01, "x={xf}");
        assert!((yf - 1.0).abs() < 0.01, "y={yf}");
    }

    #[test]
    fn vectorize_atan_1_1() {
        // atan2(1, 1) = 45 degrees
        let x = (1.0 * XY_SCALE) as i32;
        let y = (1.0 * XY_SCALE) as i32;
        let z = 0i32;

        let (_, yo, zo) = cordic(CordicMode::Vectorize, 30, x, y, z).unwrap();

        let yf = yo as f64 / XY_SCALE;
        let zf = bams_to_degrees(zo);

        assert!(yf.abs() < 0.01, "y should be ~0, got {yf}");
        assert!((zf - 45.0).abs() < 0.1, "z should be ~45°, got {zf}");
    }

    #[test]
    fn invalid_iterations_error() {
        let err = cordic::<i32>(CordicMode::Rotate, 31, 0, 0, 0).unwrap_err();
        assert_eq!(
            err,
            CordicError::InvalidIterations { requested: 31, max: 30 }
        );
        assert_eq!(err.to_string(), "invalid iterations: 31 (max 30)");
    }

    // -----------------------------------------------------------------------
    // Algorithm tests (i16)
    // -----------------------------------------------------------------------

    const BAMS16_PER_DEGREE: f64 = 65536.0 / 360.0;
    const XY_SCALE_16: f64 = 256.0;

    fn degrees_to_bams16(deg: f64) -> i16 { (deg * BAMS16_PER_DEGREE) as i16 }
    fn bams16_to_degrees(bams: i16) -> f64 { bams as f64 / BAMS16_PER_DEGREE }

    #[test]
    fn rotate_45_degrees_i16() {
        let x = (1.0 * XY_SCALE_16) as i16;
        let y = 0i16;
        let z = degrees_to_bams16(45.0);

        let (xo, yo, zo) = cordic(CordicMode::Rotate, 14, x, y, z).unwrap();

        let xf = xo as f64 / XY_SCALE_16;
        let yf = yo as f64 / XY_SCALE_16;
        let zf = bams16_to_degrees(zo);

        assert!((xf - 0.7071).abs() < 0.05, "x={xf}");
        assert!((yf - 0.7071).abs() < 0.05, "y={yf}");
        assert!(zf.abs() < 1.0, "z={zf}");
    }

    #[test]
    fn invalid_iterations_i16() {
        let err = cordic::<i16>(CordicMode::Rotate, 15, 0, 0, 0).unwrap_err();
        assert_eq!(
            err,
            CordicError::InvalidIterations { requested: 15, max: 14 }
        );
    }
}
