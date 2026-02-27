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
use trig_const::{atan, sqrt};

/// Compute arctan lookup table at compile time.
///
/// Each entry is `atan(2^(-i))` represented in Binary Angle Measurement System (BAMS)
/// for a given bit width. Scaling: full circle = 2^bits.
const fn compute_atan_table<const N: usize>(bits: u32) -> [i64; N] {
    let scale = (1u64 << bits) as f64;
    let mut table = [0i64; N];
    let mut i = 0;
    while i < N {
        let x = 1.0 / ((1u64 << i) as f64); // 2^(-i)
        // atan(x) is in radians; convert to fraction of full circle, then scale
        table[i] = (atan(x) / (2.0 * PI) * scale) as i64;
        i += 1;
    }
    table
}

/// Compute inverse gain (K) lookup table at compile time.
///
/// K(n) = product(i=0..n-1) of 1/sqrt(1 + 2^(-2i))
/// Represented as fixed-point with 30 fractional bits.
const fn compute_gain_table<const N: usize>() -> [i64; N] {
    let mut table = [0i64; N];
    let mut k = 1.0_f64;
    // K for 0 iterations = 1.0 (no rotations applied)
    table[0] = (k * (1u64 << 30) as f64) as i64;
    let mut i = 0;
    while i < N - 1 {
        let factor = 1.0 / sqrt(1.0 + 1.0 / ((1u64 << (2 * i)) as f64));
        k *= factor;
        table[i + 1] = (k * (1u64 << 30) as f64) as i64;
        i += 1;
    }
    table
}

// Generate 32-bit tables at compile time
const ATAN_TABLE_32: [i64; 30] = compute_atan_table::<30>(32);
const GAIN_TABLE_32: [i64; 31] = compute_gain_table::<31>();

#[cfg(test)]
mod tests {
    use super::*;

    // Precomputed values from the C implementation (cordic.c)
    const C_ATAN_TABLE: [i32; 30] = [
        0x20000000, // atan(2^-0)  = 45.000000 degrees
        0x12E4051D, // atan(2^-1)  = 26.565051 degrees
        0x09FB385B, // atan(2^-2)  = 14.036243 degrees
        0x051111D4, // atan(2^-3)  = 7.125016 degrees
        0x028B0D43, // atan(2^-4)  = 3.576334 degrees
        0x0145D7E1, // atan(2^-5)  = 1.789911 degrees
        0x00A2F61E, // atan(2^-6)  = 0.895174 degrees
        0x00517C55, // atan(2^-7)  = 0.447614 degrees
        0x0028BE53, // atan(2^-8)  = 0.223811 degrees
        0x00145F2E, // atan(2^-9)  = 0.111906 degrees
        0x000A2F98, // atan(2^-10) = 0.055953 degrees
        0x000517CC, // atan(2^-11) = 0.027976 degrees
        0x00028BE6, // atan(2^-12) = 0.013988 degrees
        0x000145F3, // atan(2^-13) = 0.006994 degrees
        0x0000A2F9, // atan(2^-14) = 0.003497 degrees
        0x0000517C, // atan(2^-15) = 0.001749 degrees
        0x000028BE, // atan(2^-16) = 0.000874 degrees
        0x0000145F, // atan(2^-17) = 0.000437 degrees
        0x00000A2F, // atan(2^-18) = 0.000219 degrees
        0x00000517, // atan(2^-19) = 0.000109 degrees
        0x0000028B, // atan(2^-20) = 0.000055 degrees
        0x00000145, // atan(2^-21) = 0.000027 degrees
        0x000000A2, // atan(2^-22) = 0.000014 degrees
        0x00000051, // atan(2^-23) = 0.000007 degrees
        0x00000028, // atan(2^-24) = 0.000004 degrees
        0x00000014, // atan(2^-25) = 0.000002 degrees
        0x0000000A, // atan(2^-26) = 0.000001 degrees
        0x00000005, // atan(2^-27) = 0.000000 degrees
        0x00000002, // atan(2^-28) = 0.000000 degrees
        0x00000001, // atan(2^-29) = 0.000000 degrees
    ];

    const C_K_TABLE: [i32; 31] = [
        0x40000000, // n=0, K=1.0
        0x2d413ccc, // n=1
        0x287a26c4, // n=2
        0x2744c374, // n=3
        0x26f72283, // n=4
        0x26e3b583, // n=5
        0x26ded9f5, // n=6
        0x26dda30d, // n=7
        0x26dd5552, // n=8
        0x26dd41e4, // n=9
        0x26dd3d08, // n=10
        0x26dd3bd1, // n=11
        0x26dd3b83, // n=12
        0x26dd3b70, // n=13
        0x26dd3b6b, // n=14
        0x26dd3b6a, // n=15
        0x26dd3b6a, // n=16
        0x26dd3b6a, // n=17
        0x26dd3b6a, // n=18
        0x26dd3b6a, // n=19
        0x26dd3b6a, // n=20
        0x26dd3b6a, // n=21
        0x26dd3b6a, // n=22
        0x26dd3b6a, // n=23
        0x26dd3b6a, // n=24
        0x26dd3b6a, // n=25
        0x26dd3b6a, // n=26
        0x26dd3b6a, // n=27
        0x26dd3b6a, // n=28
        0x26dd3b6a, // n=29
        0x26dd3b6a, // n=30
    ];

    #[test]
    fn atan_table_matches_c() {
        for i in 0..30 {
            let rust_val = ATAN_TABLE_32[i] as i32;
            let c_val = C_ATAN_TABLE[i];
            assert_eq!(
                rust_val, c_val,
                "atan table mismatch at index {i}: rust=0x{rust_val:08X}, c=0x{c_val:08X}"
            );
        }
    }

    #[test]
    fn gain_table_matches_c() {
        for i in 0..31 {
            let rust_val = GAIN_TABLE_32[i] as i32;
            let c_val = C_K_TABLE[i];
            assert_eq!(
                rust_val, c_val,
                "gain table mismatch at index {i}: rust=0x{rust_val:08X}, c=0x{c_val:08X}"
            );
        }
    }

    #[test]
    fn atan_table_print() {
        println!("Computed 32-bit ATAN table:");
        for (i, val) in ATAN_TABLE_32.iter().enumerate() {
            println!("  [{i:2}] 0x{val:08X}");
        }
    }

    #[test]
    fn gain_table_print() {
        println!("Computed 32-bit GAIN table:");
        for (i, val) in GAIN_TABLE_32.iter().enumerate() {
            println!("  [{i:2}] 0x{val:08X}");
        }
    }
}
