#include "tests.h"
#include <limits.h>

// Keep the native reference type even when the implementation uses emulated helpers.
typedef int64_t fft_oracle_t;

// Reach the private default output scaling for lengths too large to transform in a test.
#undef INPUT_TYPE
#define INPUT_TYPE int16_t
#define fix16_fft test_fft_default
#include <libfixmath/fix16_fft.c>

int test_fft_output_scale(void)
{
    int16_t input[4] = {INT16_MIN, INT16_MAX, 0, 0};
    fix16_t real[4], imag[4];
    test_fft_default(input, real, imag, 4);
    ASSERT_EQ_INT(real[0], -16384);
    ASSERT_EQ_INT(real[1], -536870912L);
    ASSERT_EQ_INT(imag[1], -536854528L);
    ASSERT_EQ_INT(real[2], -1073725440L);
    ASSERT_EQ_INT(real[3], -536870912L);
    ASSERT_EQ_INT(imag[3], 536854528L);

    // Apply the gain before narrowing when the unscaled DC sum exceeds 32 bits.
    for (unsigned i = 0; i < 4; i++) real[i] = fix16_maximum;
    four_point_scaled(real, imag, fix16_one / 4);
    ASSERT_EQ_INT(real[0], fix16_maximum);
    for (unsigned i = 1; i < 4; i++) ASSERT_EQ_INT(real[i], 0);
    for (unsigned i = 0; i < 4; i++) ASSERT_EQ_INT(imag[i], 0);

    unsigned checked = 0;
    for (int log_length = 2; log_length <= 31 && log_length < (int)(sizeof(unsigned) * CHAR_BIT); log_length++)
    {
        // Up to three halvings precede each of the log_length - 1 stages.
        for (int block_shift = 0; block_shift <= 3 * (log_length - 1); block_shift++)
        {
            int shift = block_shift;
            fix16_t scale = prepare_output_scale((uint32_t)1 << log_length, &shift);
            int exponent = 24 - log_length + block_shift;
            // Probe zero, the extrema and both sides of the rounding boundary.
            fix16_t half = exponent < 16 ? (fix16_t)1 << (15 - exponent) : 1;
            const fix16_t values[] = {0, 1, -1, half - 1, half, half + 1, -half + 1, -half, -half - 1, fix16_maximum, fix16_minimum};
            for (unsigned i = 0; i < sizeof(values) / sizeof(values[0]); i++)
            {
                fft_oracle_t expected = values[i];
                if (exponent >= 48)
                {
                    if (expected) continue; // Every nonzero result is out of range.
                }
                else if (exponent >= 16)
                    expected *= (fft_oracle_t)1 << (exponent - 16);
                else
                {
                    fft_oracle_t divisor = (fft_oracle_t)1 << (16 - exponent);
#ifndef FIXMATH_NO_ROUNDING
                    expected += expected < 0 ? -divisor / 2 : divisor / 2;
#elif !defined(FIXMATH_OPTIMIZE_8BIT)
                    if (expected < 0) expected -= divisor - 1;
#endif
                    expected /= divisor;
                }
                if (expected < fix16_minimum || expected > fix16_maximum) continue;
                ASSERT_EQ_INT(scale_output(values[i], scale, shift), (fix16_t)expected);
                checked++;
            }
        }
    }
    printf("  FFT output scaling values checked=%u\n", checked);
    return 0;
}
