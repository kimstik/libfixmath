#include "tests.h"
#include "tests_fft.h"

#undef INPUT_TYPE
#define INPUT_TYPE fix16_t
#define INPUT_CONVERT(x) (x)
static fix16_t output_gain;
#define OUTPUT_SCALE(n) output_gain
#define fix16_fft test_fft_unscaled
#include <libfixmath/fix16_fft.c>

int test_fft_unit_gain(void)
{
    fix16_t input[16] = {0}, real[16], imag[16];
    const fix16_t values[] = {fix16_maximum, -fix16_maximum, fix16_maximum - 1, fix16_minimum};
    output_gain = fix16_one;
    for (unsigned n = 4; n <= 16; n *= 2)
    {
        for (unsigned i = 0; i < sizeof(values) / sizeof(values[0]); i++)
        {
            input[0] = values[i];
            test_fft_unscaled(input, real, imag, n);
            for (unsigned k = 0; k < n; k++)
            {
                ASSERT_EQ_INT(real[k], values[i]);
                ASSERT_EQ_INT(imag[k], 0);
            }
        }
    }
    // Cancellation leaves all four bins in range, even though the sum of magnitudes is too large.
    input[0] = fix16_maximum - 3;
    input[1] = 1;
    input[2] = -3;
    test_fft_unscaled(input, real, imag, 4);
    ASSERT_EQ_INT(real[0], fix16_maximum - 5);
    ASSERT_EQ_INT(real[1], fix16_maximum);
    ASSERT_EQ_INT(real[2], fix16_maximum - 7);
    ASSERT_EQ_INT(real[3], fix16_maximum);
    ASSERT_EQ_INT(imag[0], 0);
    ASSERT_EQ_INT(imag[1], -1);
    ASSERT_EQ_INT(imag[2], 0);
    ASSERT_EQ_INT(imag[3], 1);

    // A magnitude bound cannot see cancellation in a four-point group or a butterfly.
    const fix16_t cancellation[][8] = {
        {INT32_MAX - 3, 0, 1, 0, -3, 0, 0, 0},
        {INT32_MAX - 2, 1, 0, 1, 0, -1, 0, 0}
    };
    for (unsigned i = 0; i < 2; i++)
    {
        for (unsigned j = 0; j < 8; j++) input[j] = cancellation[i][j];
        test_fft_unscaled(input, real, imag, 8);
        ASSERT_EQ_INT(real[i ? 0 : 1], i ? fix16_maximum - 1 : fix16_maximum);
    }

#ifndef FIXMATH_NO_OVERFLOW
    for (unsigned i = 2; i < 8; i++) input[i] = 0;
    input[0] = input[1] = fix16_from_int(20000);
    test_fft_unscaled(input, real, imag, 8);
    ASSERT_EQ_INT(real[0], fix16_overflow);
#endif

    // The raw DC product is 2^47 - 8192: it overflows only after rounding.
    const fix16_t rounding_boundary[8] = {1, 0, 600000001L, 0, 1073733631L, 0, -600000001L, 0};
    for (unsigned i = 0; i < 8; i++) input[i] = rounding_boundary[i];
    output_gain = 131073;
    test_fft_unscaled(input, real, imag, 8);
    output_gain = fix16_one;
#ifdef FIXMATH_NO_ROUNDING
    ASSERT_EQ_INT(real[0], fix16_maximum);
#else
    ASSERT_EQ_INT(real[0], fix16_overflow);
#endif
    return 0;
}
