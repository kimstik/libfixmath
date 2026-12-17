#include "tests.h"
#include "tests_fft.h"

// Keep signed Q16.16 input and request twice the normalized DFT.
#undef INPUT_TYPE
#define INPUT_TYPE fix16_t
#define INPUT_CONVERT(x) (x)
#define OUTPUT_SCALE(transform_size) (2 * fix16_one / (transform_size))
#define fix16_fft test_fft_normalized
#include <libfixmath/fix16_fft.c>

int test_fft_range_custom(void)
{
    static fix16_t input[TEST_FFT_MAX_LENGTH], real[TEST_FFT_MAX_LENGTH], imag[TEST_FFT_MAX_LENGTH];
    const fix16_t values[] = {fix16_from_int(100), fix16_from_int(-100)};
    for (unsigned length = 4; length <= TEST_FFT_MAX_LENGTH; length *= 2)
    {
        for (unsigned p = 0; p < sizeof(values) / sizeof(values[0]); p++)
        {
            for (unsigned i = 0; i < length; i++) input[i] = values[p];
            test_fft_normalized(input, real, imag, length);
            for (unsigned k = 0; k < length; k++)
            {
                double expected = k == 0 ? 2 * fix16_to_dbl(values[p]) : 0;
                ASSERT_NEAR_DOUBLE(expected, fix16_to_dbl(real[k]), 0.125,
                                   "Signed FFT length=%u bin=%u real\n", length, k);
                ASSERT_NEAR_DOUBLE(0.0, fix16_to_dbl(imag[k]), 0.125,
                                   "Signed FFT length=%u bin=%u imag\n", length, k);
            }
        }
    }

    // The initial four-point difference overflows, but every final bin fits.
    input[0] = fix16_minimum;
    input[1] = fix16_from_int(16000);
    input[2] = 0;
    input[3] = fix16_from_int(16000);
    test_fft_normalized(input, real, imag, 4);
    const fix16_t expected[] = {fix16_from_int(-384), fix16_from_int(-16384), fix16_from_int(-32384), fix16_from_int(-16384)};
    for (unsigned i = 0; i < 4; i++)
    {
        ASSERT_EQ_INT(real[i], expected[i]);
        ASSERT_EQ_INT(imag[i], 0);
    }
    // Gain 2/N: DC fits exactly even though the first block shift loses low bits.
    for (unsigned i = 0; i < 8; i++) input[i] = fix16_maximum / 2;
    test_fft_normalized(input, real, imag, 8);
    ASSERT_EQ_INT(real[0], fix16_maximum - 1);
    for (unsigned i = 1; i < 8; i++) ASSERT_EQ_INT(real[i], 0);
    for (unsigned i = 0; i < 8; i++) ASSERT_EQ_INT(imag[i], 0);
    return 0;
}
