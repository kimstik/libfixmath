#include "tests.h"
#include "tests_fft.h"

#undef INPUT_TYPE
#define INPUT_TYPE fix16_t
#define INPUT_CONVERT(x) (x)
#define OUTPUT_SCALE(n) fix16_one
#define fix16_fft test_fft_unscaled
#include <libfixmath/fix16_fft.c>

int test_fft_unit_gain(void)
{
    fix16_t input[16] = {0}, real[16], imag[16];
    const fix16_t values[] = {fix16_maximum, -fix16_maximum, fix16_maximum - 1, fix16_minimum};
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
#ifndef FIXMATH_NO_OVERFLOW
    input[0] = input[1] = fix16_from_int(20000);
    test_fft_unscaled(input, real, imag, 8);
    ASSERT_EQ_INT(real[0], fix16_overflow);
#endif
    return 0;
}
