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

#include "cordic.h"

// Precomputed arctan values using Binary Angle Measurement System (BAMS).
// 360 degrees = 2^32.
static const int32_t cordic32_atan_table[CORDIC_MAX_ITERATIONS] = {
    0x20000000, // atan(2^-0)  = 45.000000 degrees
    0x12E4051E, // atan(2^-1)  = 26.565051 degrees
    0x09FB385B, // atan(2^-2)  = 14.036243 degrees
    0x051111D4, // atan(2^-3)  = 7.125016 degrees
    0x028B0D43, // atan(2^-4)  = 3.576334 degrees
    0x0145D7E1, // atan(2^-5)  = 1.789911 degrees
    0x00A2F61E, // atan(2^-6)  = 0.895174 degrees
    0x00517C55, // atan(2^-7)  = 0.447614 degrees
    0x0028BE53, // atan(2^-8)  = 0.223811 degrees
    0x00145F2F, // atan(2^-9)  = 0.111906 degrees
    0x000A2F98, // atan(2^-10) = 0.055953 degrees
    0x000517CC, // atan(2^-11) = 0.027976 degrees
    0x00028BE6, // atan(2^-12) = 0.013988 degrees
    0x000145F3, // atan(2^-13) = 0.006994 degrees
    0x0000A2FA, // atan(2^-14) = 0.003497 degrees
    0x0000517D,  // atan(2^-15) = 0.001749 degrees
    0x000028BE,  // atan(2^-16) = 0.000874 degrees
    0x0000145F,  // atan(2^-17) = 0.000437 degrees
    0x00000A30,  // atan(2^-18) = 0.000219 degrees
    0x00000518,  // atan(2^-19) = 0.000109 degrees
    0x0000028C,  // atan(2^-20) = 0.000055 degrees
    0x00000146,  // atan(2^-21) = 0.000027 degrees
    0x000000A3,  // atan(2^-22) = 0.000014 degrees
    0x00000051,  // atan(2^-23) = 0.000007 degrees
    0x00000029,  // atan(2^-24) = 0.000004 degrees
    0x00000014,  // atan(2^-25) = 0.000002 degrees
    0x0000000A,  // atan(2^-26) = 0.000001 degrees
    0x00000005,  // atan(2^-27) = 0.000000 degrees
    0x00000003,  // atan(2^-28) = 0.000000 degrees
    0x00000001  // atan(2^-29) = 0.000000 degrees
};

// Helper macro for arithmetic shift with rounding towards zero (like division)
// to avoid drift with small negative numbers (e.g., -1 >> i == -1).
#define CORDIC_SHIFT(x, i) ((x) / (1 << (i)))

// Precomputed inverse gain values. round((1/(sqrt(1 + 2^(-2n))))*2^30)
// Size is CORDIC_MAX_ITERATIONS + 1 to handle 0..16 iterations.
static const int32_t cordic32_k_table[CORDIC_MAX_ITERATIONS + 1] = {
    0x40000000, // n=0, K=1.0
    0x2d413ccd, // n=1
    0x287a26c5, // n=2
    0x2744c375, // n=3
    0x26f72284, // n=4
    0x26e3b583, // n=5
    0x26ded9f5, // n=6
    0x26dda30d, // n=7
    0x26dd5553, // n=8
    0x26dd41e4, // n=9
    0x26dd3d09, // n=10
    0x26dd3bd2, // n=11
    0x26dd3b84, // n=12
    0x26dd3b71, // n=13
    0x26dd3b6c, // n=14
    0x26dd3b6a, // n=15
    0x26dd3b6a,  // n=16
    0x26dd3b6a,  // n=17
    0x26dd3b6a,  // n=18
    0x26dd3b6a,  // n=19
    0x26dd3b6a,  // n=20
    0x26dd3b6a,  // n=21
    0x26dd3b6a,  // n=22
    0x26dd3b6a,  // n=23
    0x26dd3b6a,  // n=24
    0x26dd3b6a,  // n=25
    0x26dd3b6a,  // n=26
    0x26dd3b6a,  // n=27
    0x26dd3b6a,  // n=28
    0x26dd3b6a,  // n=29
    0x26dd3b6a   // n=30
};

static void
cordic32_apply_gain(int32_t *x, int32_t *y, size_t iterations) {
    int64_t k = cordic32_k_table[iterations];
    int64_t x_corrected = ((int64_t)(*x) * k) >> 30;
    int64_t y_corrected = ((int64_t)(*y) * k) >> 30;
    *x = (int32_t)x_corrected;
    *y = (int32_t)y_corrected;
}

int
cordic32 (cordic_mode_t mode,
            size_t iterations, int32_t * x, int32_t * y, int32_t * z)
{
    if (iterations > CORDIC_MAX_ITERATIONS)
        return CORDIC_ERROR_INVALID_ITERATIONS;

    if (x == NULL || y == NULL || z == NULL)
        return CORDIC_ERROR_NULL_POINTER;

    if (mode != CORDIC_MODE_ROTATE && mode != CORDIC_MODE_VECTORIZE)
        return CORDIC_ERROR_INVALID_MODE;

    // Gain Correction
    // Rotate: Pre-scale to avoid overflow.
    if (mode == CORDIC_MODE_ROTATE)
        cordic32_apply_gain(x, y, iterations);

    for (int i = 0; i < iterations; i++) {
        int32_t x_new, y_new, z_new;
        int32_t x_shifted = CORDIC_SHIFT(*x, i);
        int32_t y_shifted = CORDIC_SHIFT(*y, i);
        
        if (mode == CORDIC_MODE_ROTATE) {
            if (*z < 0) {
                x_new = *x + y_shifted;
                y_new = *y - x_shifted;
                z_new = *z + cordic32_atan_table[i];
            } else {
                x_new = *x - y_shifted;
                y_new = *y + x_shifted;
                z_new = *z - cordic32_atan_table[i];
            }
        } else if (mode == CORDIC_MODE_VECTORIZE) {
            if (*y < 0) {
                x_new = *x - y_shifted;
                y_new = *y + x_shifted;
                z_new = *z - cordic32_atan_table[i];
            } else {
                x_new = *x + y_shifted;
                y_new = *y - x_shifted;
                z_new = *z + cordic32_atan_table[i];
            }
        } 
        *x = x_new;
        *y = y_new;
        *z = z_new;
    }

    // Vectorize: Post-scale to maintain precision.
    if (mode == CORDIC_MODE_VECTORIZE)
        cordic32_apply_gain(x, y, iterations);

    return CORDIC_ERROR_NONE;
}

const char *
cordicerr (cordic_error_t err) {
    switch (err) {
        case CORDIC_ERROR_NONE:
            return "No error";
        case CORDIC_ERROR_INVALID_ITERATIONS:
            return "Invalid number of iterations";
        case CORDIC_ERROR_NULL_POINTER:
            return "Null pointer provided";
        case CORDIC_ERROR_INVALID_MODE:
            return "Invalid CORDIC mode";
        default:
            return "Unknown error";
    }
}
