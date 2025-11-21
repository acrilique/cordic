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

#ifndef CORDIC_H
#define CORDIC_H

#include <stddef.h>
#include <stdint.h>

#define CORDIC_MAX_ITERATIONS 30

typedef enum _cordic_error_t {
    CORDIC_ERROR_NONE = 0,
    CORDIC_ERROR_INVALID_ITERATIONS = -1,
    CORDIC_ERROR_NULL_POINTER = -2,
    CORDIC_ERROR_INVALID_MODE = -3
} cordic_error_t;

typedef enum _cordic_mode_t {
    CORDIC_MODE_ROTATE,
    CORDIC_MODE_VECTORIZE
} cordic_mode_t;

// Runs CORDIC algorithm for a set number of iterations.
// 
// Args:
//   mode: Operation mode (ROTATE or VECTORIZE)
//   iterations: Number of iterations (max 16)
//   x, y: Input vector coordinates (arbitrary units, but must be same scale)
//   z: Angle in Binary Angle Measurement System (BAMS). 
//      0 = 0 degrees, INT32_MAX = 180 degrees, INT32_MIN = -180 degrees.
//      Scaling factor: 360 degrees = 2^32
int 
cordic32 (cordic_mode_t mode,
            size_t iterations, int32_t * x, int32_t * y, int32_t * z);

const char *
cordicerr (cordic_error_t err);

#endif // CORDIC_H
