#include "tests.h"

void fix16_fft(uint8_t *input, fix16_t *real, fix16_t *imag, unsigned transform_length);

// Select one channel of an interleaved input without changing conversion or scaling.
#define INPUT_SAMPLE_INDEX(x) (2 * (x))
#define fix16_fft test_fft_interleaved
#include <libfixmath/fix16_fft.c>
#undef fix16_fft

int test_fft_index(void)
{
    for (unsigned length = 4; length <= 32; length *= 2)
    {
        uint8_t input[length], interleaved[2 * length];
        fix16_t real[length], imag[length], expected_real[length], expected_imag[length];
        for (unsigned i = 0; i < length; i++)
        {
            input[i] = i + 1;
            interleaved[2 * i] = input[i];
            interleaved[2 * i + 1] = 200 + i;
        }
        fix16_fft(input, expected_real, expected_imag, length);
        test_fft_interleaved(interleaved, real, imag, length);
        printf("  Interleaved FFT length=%u DC raw=%ld expected=%ld\n", length, (long)real[0], (long)expected_real[0]);
        if (length == 8) ASSERT_EQ_INT(real[0], 9 * (fix16_one / 2));
        for (unsigned k = 0; k < length; k++)
        {
            ASSERT_EQ_INT(real[k], expected_real[k]);
            ASSERT_EQ_INT(imag[k], expected_imag[k]);
        }
    }
    return 0;
}
