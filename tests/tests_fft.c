#include "tests_fft.h"
#include "tests.h"

void fix16_fft(uint8_t *input, fix16_t *real, fix16_t *imag, unsigned transform_length);
void test_fft_custom(int16_t *input, fix16_t *real, fix16_t *imag, unsigned transform_length);

int test_fft_four_point(void)
{
    uint8_t input[4] = {1, 2, 3, 4};
    fix16_t real[4], imag[4];
    const fix16_t expected_real[4] = {163840, -32768, -32768, -32768};
    const fix16_t expected_imag[4] = {0, 32768, 0, -32768};

    fix16_fft(input, real, imag, 4);
    for (unsigned i = 0; i < 4; i++)
    {
        ASSERT_EQ_INT(real[i], expected_real[i]);
        ASSERT_EQ_INT(imag[i], expected_imag[i]);
    }

    uint8_t high_input[4] = {128, 255, 128, 255};
    fix16_fft(high_input, real, imag, 4);
    const fix16_t high_real[4] = {12550144, 0, -4161536, 0};
    for (unsigned i = 0; i < 4; i++)
    {
        ASSERT_EQ_INT(real[i], high_real[i]);
        ASSERT_EQ_INT(imag[i], 0);
    }

    union { uint8_t input[4]; fix16_t real[4]; } shared = {{1, 2, 3, 4}};
    fix16_fft(shared.input, shared.real, imag, 4);
    for (unsigned i = 0; i < 4; i++)
    {
        ASSERT_EQ_INT(shared.real[i], expected_real[i]);
        ASSERT_EQ_INT(imag[i], expected_imag[i]);
    }
    return 0;
}

// Compare all bins of small transforms against the normalized direct DFT.
int test_fft_small(void)
{
    const double pi = acos(-1.0);

    for (unsigned length = 8; length <= 32; length *= 2)
    {
        uint8_t input[length];
        fix16_t real[length], imag[length];
        for (unsigned i = 0; i < length; i++)
            input[i] = (i * 7 + 3) % 17;
        fix16_fft(input, real, imag, length);
        double max_error = 0;
        for (unsigned k = 0; k < length; k++)
        {
            double expected_real = 0, expected_imag = 0;
            for (unsigned i = 0; i < length; i++)
            {
                double angle = 2 * pi * k * i / length;
                expected_real += input[i] * cos(angle) / length;
                expected_imag -= input[i] * sin(angle) / length;
            }
            double re_error = fabs(fix16_to_dbl(real[k]) - expected_real);
            double im_error = fabs(fix16_to_dbl(imag[k]) - expected_imag);
            if (re_error > max_error) max_error = re_error;
            if (im_error > max_error) max_error = im_error;
            // Baseline trig and conversion quantization exceed 0.01 for this input.
            ASSERT_NEAR_DOUBLE(expected_real, fix16_to_dbl(real[k]), 0.016,
                               "FFT length=%u bin=%u real\n", length, k);
            ASSERT_NEAR_DOUBLE(expected_imag, fix16_to_dbl(imag[k]), 0.016,
                               "FFT length=%u bin=%u imag\n", length, k);
        }
        printf("  FFT length=%u max component error=%.8f\n", length, max_error);
    }
    return 0;
}

// The customized conversion uses signed input and an unnormalized output scale.
int test_fft_scaling(void)
{
    int16_t input[8] = {1, -2, 3, -4, 5, -6, 7, -8};
    fix16_t real[8], imag[8];
    const double pi = acos(-1.0);

    test_fft_custom(input, real, imag, 8);
    double max_error = 0;
    for (unsigned k = 0; k < 8; k++)
    {
        double expected_real = 0, expected_imag = 0;
        for (unsigned i = 0; i < 8; i++)
        {
            double angle = 2 * pi * k * i / 8;
            expected_real += input[i] * cos(angle);
            expected_imag -= input[i] * sin(angle);
        }
        double re_error = fabs(fix16_to_dbl(real[k]) - expected_real);
        double im_error = fabs(fix16_to_dbl(imag[k]) - expected_imag);
        if (re_error > max_error) max_error = re_error;
        if (im_error > max_error) max_error = im_error;
        ASSERT_NEAR_DOUBLE(expected_real, fix16_to_dbl(real[k]), 0.04,
                           "Custom FFT bin=%u real\n", k);
        ASSERT_NEAR_DOUBLE(expected_imag, fix16_to_dbl(imag[k]), 0.04,
                           "Custom FFT bin=%u imag\n", k);
    }
    printf("  Custom FFT length=8 max component error=%.8f\n", max_error);
    return 0;
}

// A sparse input isolates the phase calculation from intermediate range growth.
int test_fft_phase(void)
{
#ifdef TEST_FFT_LARGE
    const unsigned length = 65536;
    static uint8_t input[65536];
    static fix16_t real[65536], imag[65536];
    const double pi = acos(-1.0);
    input[1] = 255;
    fix16_fft(input, real, imag, length);

    double max_error = 0;
    for (unsigned k = 0; k < length; k++)
    {
        double angle = 2 * pi * k / length;
        double expected_real = 255.0 * cos(angle) / length;
        double expected_imag = -255.0 * sin(angle) / length;
        double re_error = fabs(fix16_to_dbl(real[k]) - expected_real);
        double im_error = fabs(fix16_to_dbl(imag[k]) - expected_imag);
        if (re_error > max_error) max_error = re_error;
        if (im_error > max_error) max_error = im_error;
        // Allow trig approximation and quantization, but not wrapped phases.
        ASSERT_NEAR_DOUBLE(expected_real, fix16_to_dbl(real[k]), 0.0002,
                           "Sparse FFT length=%u bin=%u real\n", length, k);
        ASSERT_NEAR_DOUBLE(expected_imag, fix16_to_dbl(imag[k]), 0.0002,
                           "Sparse FFT length=%u bin=%u imag\n", length, k);
    }
    printf("  Sparse FFT length=%u max component error=%.8f\n", length, max_error);
#else
    printf("  Sparse FFT skipped: TEST_FFT_LARGE is disabled\n");
#endif
    return 0;
}

// Repeated four-sample signals have a sparse, exactly known normalized DFT.
int test_fft_range(void)
{
    static uint8_t input[TEST_FFT_MAX_LENGTH];
    static fix16_t real[TEST_FFT_MAX_LENGTH], imag[TEST_FFT_MAX_LENGTH];
    const uint8_t patterns[][4] = {{255, 255, 255, 255}, {255, 0, 255, 0}, {255, 128, 0, 128}};
    for (unsigned length = 4; length <= TEST_FFT_MAX_LENGTH; length *= 2)
    {
        for (unsigned p = 0; p < sizeof(patterns) / sizeof(patterns[0]); p++)
        {
            const uint8_t *x = patterns[p];
            const double expected[4] = {(x[0] + x[1] + x[2] + x[3]) / 4.0,
                                       (x[0] - x[2]) / 4.0,
                                       (x[0] - x[1] + x[2] - x[3]) / 4.0,
                                       (x[0] - x[2]) / 4.0};
            for (unsigned i = 0; i < length; i++) input[i] = x[i % 4];
            fix16_fft(input, real, imag, length);
            double max_error = 0;
            for (unsigned k = 0; k < length; k++)
            {
                double re = k % (length / 4) == 0 ? expected[k / (length / 4)] : 0;
                double re_error = fabs(fix16_to_dbl(real[k]) - re);
                double im_error = fabs(fix16_to_dbl(imag[k]));
                if (re_error > max_error) max_error = re_error;
                if (im_error > max_error) max_error = im_error;
                // Allow accumulated twiddle approximation, not clipping or wrapping.
                ASSERT_NEAR_DOUBLE(re, fix16_to_dbl(real[k]), 0.125,
                                   "Range FFT length=%u pattern=%u bin=%u real\n", length, p, k);
                ASSERT_NEAR_DOUBLE(0.0, fix16_to_dbl(imag[k]), 0.125,
                                   "Range FFT length=%u pattern=%u bin=%u imag\n", length, p, k);
            }
            printf("  Range FFT length=%u pattern=%u max component error=%.8f\n", length, p, max_error);
        }
    }
    return test_fft_range_custom();
}

int test_fft(void)
{
    TEST(test_fft_four_point());
    TEST(test_fft_small());
    TEST(test_fft_legacy_index());
    TEST(test_fft_index());
    TEST(test_fft_unit_gain());
    TEST(test_fft_scaling());
    TEST(test_fft_phase_floor());
    TEST(test_fft_output_scale());
    TEST(test_fft_phase());
    return 0;
}
