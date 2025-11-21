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

#include <stdio.h>
#include <getopt.h>
#include <stdlib.h>
#include <string.h>
#include "cordic.h"

#define DEFAULT_ITERATIONS CORDIC_MAX_ITERATIONS
#define DEG_TO_RAD(x) ((x) * M_PI / 180.0)

// Conversion factor: 2^32 / 360.0
// We use a double for the constant to ensure precision during multiplication.
// 4294967296.0 / 360.0 = 11930464.711111111111111111111111
#define BAMS_PER_DEGREE (4294967296.0 / 360.0)
// Scaling factor for x and y to preserve precision with integer arithmetic
// 2^16 = 65536. Allows inputs up to ~32000 without overflow.
#define XY_SCALE 65536.0

static int32_t degrees_to_bams(double degrees) {
    return (int32_t)(degrees * BAMS_PER_DEGREE);
}

static double bams_to_degrees(int32_t bams) {
    return (double)bams / BAMS_PER_DEGREE;
}

static void print_usage(const char *prog_name) {
    fprintf(stderr, "Usage: %s [options]\n", prog_name);
    fprintf(stderr, "Options:\n");
    fprintf(stderr, "  -m, --mode <rotate|vectorize>  Operation mode (default: rotate)\n");
    fprintf(stderr, "  -i, --iterations <N>           Number of iterations (0-%d, default: %d)\n", 
            CORDIC_MAX_ITERATIONS, DEFAULT_ITERATIONS);
    fprintf(stderr, "  -x <value>                     X coordinate (float)\n");
    fprintf(stderr, "  -y <value>                     Y coordinate (float)\n");
    fprintf(stderr, "  -z <degrees>                   Z angle in degrees (float)\n");
    fprintf(stderr, "  -h, --help                     Show this help message\n");
}

int main(int argc, char *argv[]) {
    cordic_mode_t mode = CORDIC_MODE_ROTATE;
    int iterations = DEFAULT_ITERATIONS;
    double x_in_val = 0.0;
    double y_in_val = 0.0;
    double z_deg_in = 0.0;
    
    int opt;
    int option_index = 0;

    static struct option long_options[] = {
        {"mode",       required_argument, 0, 'm'},
        {"iterations", required_argument, 0, 'i'},
        {"x",          required_argument, 0, 'x'},
        {"y",          required_argument, 0, 'y'},
        {"z",          required_argument, 0, 'z'},
        {"help",       no_argument,       0, 'h'},
        {0, 0, 0, 0}
    };

    while (1) {
        opt = getopt_long(argc, argv, "m:i:x:y:z:h", long_options, &option_index);

        if (opt == -1)
            break;

        switch (opt) {
        case 'm':
            if (strcmp(optarg, "rotate") == 0) {
                mode = CORDIC_MODE_ROTATE;
            } else if (strcmp(optarg, "vectorize") == 0) {
                mode = CORDIC_MODE_VECTORIZE;
            } else {
                fprintf(stderr, "Error: Invalid mode '%s'. Use 'rotate' or 'vectorize'.\n", optarg);
                return 1;
            }
            break;
        case 'i':
            iterations = atoi(optarg);
            if (iterations < 0 || iterations > CORDIC_MAX_ITERATIONS) {
                fprintf(stderr, "Error: Iterations must be between 0 and %d.\n", CORDIC_MAX_ITERATIONS);
                return 1;
            }
            break;
        case 'x':
            x_in_val = strtod(optarg, NULL);
            break;
        case 'y':
            y_in_val = strtod(optarg, NULL);
            break;
        case 'z':
            z_deg_in = strtod(optarg, NULL);
            break;
        case 'h':
            print_usage(argv[0]);
            return 0;
        default:
            print_usage(argv[0]);
            return 1;
        }
    }

    // Prepare inputs
    int32_t z_in = degrees_to_bams(z_deg_in);
    // Scale inputs to fixed point representation
    int32_t x_in = (int32_t)(x_in_val * XY_SCALE);
    int32_t y_in = (int32_t)(y_in_val * XY_SCALE);
    
    int32_t x_out = x_in;
    int32_t y_out = y_in;
    int32_t z_out = z_in;

    printf("CORDIC Parameters:\n");
    printf("  Mode:       %s\n", (mode == CORDIC_MODE_ROTATE) ? "ROTATE" : "VECTORIZE");
    printf("  Iterations: %d\n", iterations);
    printf("  Input:      x=%f, y=%f, z=%f deg\n", x_in_val, y_in_val, z_deg_in);
    printf("  Scaled:     x=%d, y=%d, z=%d BAMS\n", x_in, y_in, z_in);

    // Run CORDIC
    int ret = cordic32(mode, iterations, &x_out, &y_out, &z_out);

    if (ret != CORDIC_ERROR_NONE) {
        fprintf(stderr, "Error running CORDIC: %s (%d)\n", cordicerr(ret), ret);
        return 1;
    }

    // Output results
    double z_deg_out = bams_to_degrees(z_out);
    double x_out_val = (double)x_out / XY_SCALE;
    double y_out_val = (double)y_out / XY_SCALE;
    
    printf("Output:\n");
    printf("  x:          %f (%d)\n", x_out_val, x_out);
    printf("  y:          %f (%d)\n", y_out_val, y_out);
    printf("  z:          %f deg (%d BAMS)\n", z_deg_out, z_out);

    return 0;
}
