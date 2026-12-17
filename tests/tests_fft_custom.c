#include "tests.h"
#include "tests_fft.h"

static unsigned phase_blocksize, phase_index, phase_checked;
static int phase_mismatch;

// Observe the exact old phase wherever its 32-bit product was representable.
static fix16_t test_fft_cos(fix16_t angle)
{
    if (phase_blocksize)
    {
        if (phase_index <= UINT32_MAX / (uint32_t)fix16_pi)
        {
            fix16_t expected = (uint32_t)fix16_pi * phase_index / phase_blocksize;
            if (angle != expected && !phase_mismatch)
            {
                printf("  FFT phase blocksize=%u index=%u actual=%ld expected=%ld\n",
                       phase_blocksize, phase_index, (long)angle, (long)expected);
                phase_mismatch = 1;
            }
            phase_checked++;
        }
        if (++phase_index == phase_blocksize)
        {
            phase_index = 0;
            phase_blocksize *= 2;
        }
    }
    return fix16_cos(angle);
}

// Exercise the FFT's compile-time conversion and scaling contract separately.
#undef INPUT_TYPE
#define INPUT_TYPE int16_t
#define INPUT_CONVERT(x) ((fix16_t)(x) * 128)
#define OUTPUT_SCALE(transform_size) (fix16_one * 512)
#define fix16_fft test_fft_custom
#define fix16_cos test_fft_cos
#include <libfixmath/fix16_fft.c>

int test_fft_phase_floor(void)
{
    const unsigned length = TEST_FFT_MAX_LENGTH / 2;
    static int16_t input[TEST_FFT_MAX_LENGTH / 2];
    static fix16_t real[TEST_FFT_MAX_LENGTH / 2], imag[TEST_FFT_MAX_LENGTH / 2];
    phase_blocksize = 4;
    phase_index = phase_checked = 0;
    phase_mismatch = 0;
    test_fft_custom(input, real, imag, length);
    ASSERT_EQ_INT(phase_mismatch, 0);
    ASSERT_EQ_INT(phase_blocksize, length);
    ASSERT_EQ_INT((int)phase_index, 0);
    printf("  FFT exact safe-product phases checked=%u\n", phase_checked);
    phase_blocksize = 0;
    return 0;
}
