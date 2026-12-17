#ifndef TESTS_FFT_H
#define TESTS_FFT_H

// Large regression buffers are enabled explicitly by the host test build.
#ifdef TEST_FFT_LARGE
#define TEST_FFT_MAX_LENGTH 131072
#else
#define TEST_FFT_MAX_LENGTH 32
#endif

int test_fft(void);
int test_fft_four_point(void);
int test_fft_small(void);
int test_fft_index(void);
int test_fft_legacy_index(void);
int test_fft_unit_gain(void);
int test_fft_scaling(void);
int test_fft_phase(void);
int test_fft_phase_floor(void);
int test_fft_output_scale(void);
int test_fft_range(void);
int test_fft_range_custom(void);

#endif // TESTS_FFT_H
