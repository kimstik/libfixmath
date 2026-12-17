#include "tests.h"
#include "tests_fft.h"

// INPUT_INDEX maps only the two four-point group bases in an eight-point FFT.
static const unsigned group_base[2] = {1, 0};
static unsigned calls;
#define INPUT_INDEX(x) (calls++, group_base[x])
#define fix16_fft test_fft_legacy
#include <libfixmath/fix16_fft.c>

int test_fft_legacy_index(void)
{
    fft_input_t input[8] = {0, 8, 0, 0, 0, 0, 0, 0};
    fix16_t real[8], imag[8];
    calls = 0;
    test_fft_legacy(input, real, imag, 8);
    ASSERT_EQ_INT(calls, 2);
    for (unsigned k = 0; k < 8; k++)
    {
        ASSERT_EQ_INT(real[k], fix16_one);
        ASSERT_EQ_INT(imag[k], 0);
    }
    return 0;
}
