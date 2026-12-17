/* Real-input FFT implementation using the libfixmath fix16_t datatype.
 * Not the fastest implementation ever, but has a small code size.
 *
 * Refer to http://www.dspguide.com/ch12/2.htm for information on the
 * algorithm.
 *
 * (c) 2012 Petteri Aimonen <jpa @ kapsi.fi>
 * This file is released to public domain.
 */

#ifdef __KERNEL__
#include <linux/types.h>
#else
#include <stdint.h>
#endif
#include "fix16.h"
#include "int64.h"

// You can change the input datatype and intermediate scaling here.
// By default, the output is divided by the transform length to get a normalized FFT.
// Input_convert determines the scaling of intermediate values. Multiplication by 256
// gives a nice compromise between precision and numeric range.
#ifndef INPUT_TYPE
#define INPUT_TYPE uint8_t
#endif

#ifndef INPUT_CONVERT
// The default conversion supports integer samples in [-8388608, 8388607].
// Use a custom conversion for wider samples. Unsigned arithmetic avoids signed overflow.
#define INPUT_CONVERT(x) ((fix16_t)((uint32_t)(fix16_t)(x) * 256u))
#endif

// INPUT_INDEX maps the group base once, with a fixed sample stride of N/4.
// For interleaved data, map each logical sample with INPUT_SAMPLE_INDEX instead.
#ifndef INPUT_SAMPLE_INDEX
#define INPUT_SAMPLE_INDEX(x) (x)
#endif

// Define OUTPUT_SCALE(transform_size) to replace the default gain of 256 / transform_size.

static int sums_fit_exact(fix16_t *real, fix16_t *imag, unsigned length, unsigned blocksize);

static int fits_fix16(int64_t value)
{
    return int64_hi(value) == ((int32_t)int64_lo(value) < 0 ? -1 : 0);
}

static int64_t wide_add(fix16_t a, fix16_t b)
{
    return int64_add(int64_from_int32(a), int64_from_int32(b));
}

static int64_t wide_sub(fix16_t a, fix16_t b)
{
    return int64_sub(int64_from_int32(a), int64_from_int32(b));
}

// A full-scale sample need not lose low bits if the other terms leave room.
// Bound each four-point sum, or each even component plus the rotated odd pair.
static int sums_fit(const fix16_t *real, const fix16_t *imag, unsigned length, unsigned blocksize)
{
    uint32_t limit = fix16_maximum;
    if (!imag)
    {
        for (unsigned i = 0; i < length; i += 4)
        {
            uint32_t room = limit;
            for (unsigned j = i; j < i + 4; j++)
            {
                uint32_t magnitude = fix_abs(real[j]);
                if (magnitude > room) return 0;
                room -= magnitude;
            }
        }
    }
    else
    {
        // |sin| and |cos| are at most one, so neither product grows in magnitude.
        for (unsigned base = 0; base < length; base += 2 * blocksize)
        {
            for (unsigned i = base; i < base + blocksize; i++)
            {
                uint32_t re = fix_abs(real[i + blocksize]);
                uint32_t im = fix_abs(imag[i + blocksize]);
                if (re > limit || im > limit - re) return 0;
                uint32_t room = limit - re - im;
                if (fix_abs(real[i]) > room || fix_abs(imag[i]) > room) return 0;
            }
        }
    }
    return 1;
}

// Return the common binary exponent to restore during output scaling.
static unsigned scale_block(fix16_t *real, fix16_t *imag, unsigned length, unsigned blocksize, int64_t *dc)
{
    uint32_t peak = 0;
    for (unsigned i = 0; i < length; i++)
    {
        uint32_t magnitude = fix_abs(real[i]);
        if (magnitude > peak) peak = magnitude;
        if (imag)
        {
            magnitude = fix_abs(imag[i]);
            if (magnitude > peak) peak = magnitude;
        }
    }

    if (peak <= (uint32_t)fix16_maximum / 4 || sums_fit(real, imag, length, blocksize) || sums_fit_exact(real, imag, length, blocksize))
        return 0;

    if (dc)
    {
        *dc = int64_from_int32(0);
        unsigned stride = imag ? blocksize : 1;
        for (unsigned i = 0; i < length; i += stride)
            *dc = int64_add(*dc, int64_from_int32(real[i]));
    }

    unsigned shift = 0;
    while (peak > (uint32_t)fix16_maximum / 4)
    {
        peak = (peak + 1) / 2;
        shift++;
    }
    fix16_t scale = fix16_one >> shift;
    for (unsigned i = 0; i < length; i++)
    {
        real[i] = fix16_mul(real[i], scale);
        if (imag) imag[i] = fix16_mul(imag[i], scale);
    }
    return shift;
}

// If the gain cannot absorb the whole exponent, restore the rest in the value.
// With such a large gain, a value that cannot be doubled cannot fit at the output.
static fix16_t scale_output(fix16_t value, fix16_t scale, int shift)
{
#ifndef OUTPUT_SCALE
    // Beyond 2^24 points the default unit gain can leave a negative exponent.
    // Divide first in a direction that cannot change fix16_mul's final rounding.
    if (shift < 0)
    {
#if defined(FIXMATH_NO_ROUNDING) && !defined(FIXMATH_OPTIMIZE_8BIT)
        value >>= -shift; // Floor before floor.
#else
        value /= 1 << -shift; // Toward zero before truncation or rounding half away.
#endif
        shift = 0;
    }
#endif
#ifdef FIXMATH_NO_OVERFLOW
    if (shift > 0)
    {
        int64_t product = int64_mul_i32_i32(value, scale);
        if (shift >= 48) return 0;
        if (shift >= 16) return (fix16_t)(int64_lo(product) << (shift - 16));
        unsigned bits = 16 - shift;
        int negative = int64_hi(product) < 0;
#ifndef FIXMATH_NO_ROUNDING
        product = int64_add(product, int64_from_int32(((int32_t)1 << (bits - 1)) - negative));
#elif defined(FIXMATH_OPTIMIZE_8BIT)
        if (negative) product = int64_add(product, int64_from_int32(((int32_t)1 << bits) - 1));
#else
        (void)negative;
#endif
        return (fix16_t)int64_lo(int64_shift(product, -(int)bits));
    }
#else
    while (shift--)
    {
        if (value < fix16_minimum / 2 || value > fix16_maximum / 2)
            return fix16_overflow;
        value *= 2;
    }
#endif
    return fix16_mul(value, scale);
}

// Split off the integral part before multiplying: the full product can exceed 64 bits.
static fix16_t scale_wide_output(int64_t value, fix16_t scale)
{
    int64_t integer = int64_shift(value, -16);
#ifndef FIXMATH_NO_OVERFLOW
    // Even a raw gain of one gives overflow (or the minimum, which has the same encoding).
    if (scale && !fits_fix16(integer)) return fix16_overflow;
#endif
    int64_t whole = int64_mul_i32_i32((int32_t)int64_lo(integer), scale);
    int64_t fraction = int64_mul_i32_i32(int64_lo(value) & 0xffffu, scale);
    int negative = int64_cmp_lt(value, int64_from_int32(0)) != (scale < 0);
#ifndef FIXMATH_NO_ROUNDING
    fraction = int64_add(fraction, int64_from_int32(negative ? 32767 : 32768));
#elif defined(FIXMATH_OPTIMIZE_8BIT)
    if (negative) fraction = int64_add(fraction, int64_from_int32(65535));
#else
    (void)negative;
#endif
    int64_t result = int64_add(whole, int64_shift(fraction, -16));
#ifndef FIXMATH_NO_OVERFLOW
    if (int64_cmp_lt(result, int64_from_int32(fix16_minimum)) || int64_cmp_gt(result, int64_from_int32(fix16_maximum)))
        return fix16_overflow;
#endif
    return (fix16_t)int64_lo(result);
}

// Apply the output gain before narrowing a standalone four-point transform.
static void four_point_scaled(fix16_t *real, fix16_t *imag, fix16_t scale)
{
    int64_t x0 = int64_from_int32(real[0]);
    int64_t x1 = int64_from_int32(real[1]);
    int64_t x2 = int64_from_int32(real[2]);
    int64_t x3 = int64_from_int32(real[3]);
    int64_t even = int64_add(x0, x2);
    int64_t odd = int64_add(x1, x3);
    real[0] = scale_wide_output(int64_add(even, odd), scale);
    real[2] = scale_wide_output(int64_sub(even, odd), scale);
    real[1] = real[3] = scale_wide_output(int64_sub(x0, x2), scale);
    imag[0] = imag[2] = 0;
    imag[1] = scale_wide_output(int64_sub(x3, x1), scale);
    imag[3] = scale_wide_output(int64_sub(x1, x3), scale);
}

// Fast calculation of DFT for a 4-point signal. Based on the simplicity
// of 4-point sinewave. All inputs are loaded before writing in place.
static void four_point_dft(fix16_t *real, fix16_t *imag)
{
    fix16_t x0 = real[0];
    fix16_t x1 = real[1];
    fix16_t x2 = real[2];
    fix16_t x3 = real[3];
    
    // The final sums fit, but individual partial sums need not fit when terms cancel.
    real[0] = (fix16_t)((uint32_t)x0 + (uint32_t)x1 + (uint32_t)x2 + (uint32_t)x3);
    imag[0] = 0;
    real[1] = x0 - x2;
    imag[1] = x3 - x1;
    real[2] = (fix16_t)((uint32_t)x0 - (uint32_t)x1 + (uint32_t)x2 - (uint32_t)x3);
    imag[2] = 0;
    real[3] = x0 - x2;
    imag[3] = x1 - x3;
}

// Mix N blocksize-sized transforms pairwise together to get N/2 2*blocksize-sized transforms.
static int butterfly(fix16_t *real, fix16_t *imag, unsigned blocksize, unsigned blockpairs, int check_only)
{
    unsigned i, j;
    fix16_t angle = 0;
    const fix16_t angle_step = fix16_pi / blocksize;
    const unsigned angle_remainder = fix16_pi % blocksize;
    unsigned remainder = 0;
    for (i = 0; i < blocksize; i++)
    {
        fix16_t c = fix16_cos(angle);
        fix16_t s = -fix16_sin(angle);
        // Axis rotations are exact. Even a small gain error compounds at every stage.
        if (i == 0)
        {
            c = fix16_one;
            s = 0;
        }
        else if (i == blocksize / 2)
        {
            c = 0;
            s = -fix16_one;
        }
        
        // Keep pointers at block starts so the final increment is exactly one-past.
        fix16_t *rp = real;
        fix16_t *ip = imag;
        for (j = 0; j < blockpairs; j++)
        {
            fix16_t odd_real = rp[i + blocksize], odd_imag = ip[i + blocksize];
            // The only out-of-range product with a unit-bounded coefficient is MIN * -1.
            if (check_only && ((c == -fix16_one || s == -fix16_one) &&
                (odd_real == fix16_minimum || odd_imag == fix16_minimum))) return 0;
            fix16_t rc = fix16_mul(odd_real, c), is = fix16_mul(odd_imag, s);
            fix16_t ic = fix16_mul(odd_imag, c), rs = fix16_mul(odd_real, s);
            if (check_only)
            {
                int64_t real_rotated = wide_sub(rc, is), imag_rotated = wide_add(ic, rs);
                if (!fits_fix16(real_rotated) || !fits_fix16(imag_rotated)) return 0;
                fix16_t re = (fix16_t)int64_lo(real_rotated), im = (fix16_t)int64_lo(imag_rotated);
                if (!fits_fix16(wide_sub(rp[i], re)) || !fits_fix16(wide_add(rp[i], re)) ||
                    !fits_fix16(wide_sub(ip[i], im)) || !fits_fix16(wide_add(ip[i], im))) return 0;
            }
            else
            {
                fix16_t re = rc - is, im = ic + rs;
                rp[i + blocksize] = rp[i] - re;
                ip[i + blocksize] = ip[i] - im;
                rp[i] += re;
                ip[i] += im;
            }

            rp += blocksize * 2;
            ip += blocksize * 2;
        }

        // Carry the fractional step to preserve floor(pi * i / blocksize).
        angle += angle_step;
        remainder += angle_remainder;
        if (remainder >= blocksize)
        {
            remainder -= blocksize;
            angle++;
        }
    }
    return 1;
}

// The magnitude bound can reject safe blocks when terms cancel.
static int sums_fit_exact(fix16_t *real, fix16_t *imag, unsigned length, unsigned blocksize)
{
    if (imag)
        return butterfly(real, imag, blocksize, length / (2 * blocksize), 1);

    for (unsigned i = 0; i < length; i += 4)
    {
        int64_t even = wide_add(real[i], real[i + 2]);
        int64_t odd = wide_add(real[i + 1], real[i + 3]);
        if (!fits_fix16(int64_add(even, odd)) || !fits_fix16(int64_sub(even, odd)) ||
            !fits_fix16(wide_sub(real[i], real[i + 2])) ||
            !fits_fix16(wide_sub(real[i + 1], real[i + 3])) ||
            !fits_fix16(wide_sub(real[i + 3], real[i + 1]))) return 0;
    }
    return 1;
}

// Reverse bits in a 32-bit number
static uint32_t rbit_32(uint32_t x)
{
#if defined(__GNUC__) && defined(__ARM_ARCH_7M__)
    __asm__("rbit %0,%0" : "=r"(x) : "0"(x));
    return x;
#else
    x = (((x & 0xaaaaaaaa) >> 1) | ((x & 0x55555555) << 1));
	x = (((x & 0xcccccccc) >> 2) | ((x & 0x33333333) << 2));
	x = (((x & 0xf0f0f0f0) >> 4) | ((x & 0x0f0f0f0f) << 4));
	x = (((x & 0xff00ff00) >> 8) | ((x & 0x00ff00ff) << 8));
	return((x >> 16) | (x << 16));
#endif
}

// Reverse bits in an n-bit number.
static uint32_t rbit_n(uint32_t x, unsigned n)
{
    return n ? rbit_32(x << (32 - n)) : 0;
}

// Base-2 integer logarithm
static int ilog2(unsigned x)
{
    int result = -1;
    while (x)
    {
        x >>= 1;
        result++;
    }
    return result;
}

// Return the output gain with as much of the binary exponent folded in as fits.
static fix16_t prepare_output_scale(unsigned transform_length, int *shift)
{
#ifdef OUTPUT_SCALE
    fix16_t scale = OUTPUT_SCALE(transform_length);
    (void)transform_length;
#else
    // Keep the default gain 2^24 / N exact as raw 1 with exponent 24 - log2(N).
    fix16_t scale = 1;
    *shift += 24 - ilog2(transform_length);
#endif
    // Combine the exponent with the gain before multiplying, retaining low bits.
    while (*shift > 0 && scale >= fix16_minimum / 2 && scale <= fix16_maximum / 2)
    {
        scale *= 2;
        (*shift)--;
    }
    return scale;
}

// Compute a transform of the real-valued input array, and store results in two arrays.
// Size of each array is the same as transform_length.
// Output buffers must not overlap. Input may share imag, or real for length four, when the types match.
// Transform length must be a power of two and at least 4.
void fix16_fft(INPUT_TYPE *input, fix16_t *real, fix16_t *imag, unsigned transform_length)
{
    int log_length = ilog2(transform_length);
    transform_length = 1u << log_length;

    unsigned i;
    for (i = 0; i < transform_length / 4; i++)
    {
        unsigned index = rbit_n(i, log_length - 2);
        unsigned stride = transform_length / 4;
        INPUT_TYPE *base = input;
#ifdef INPUT_INDEX
        base += INPUT_INDEX(index);
        index = 0;
#endif
        // Read the whole group before writing to a possibly shared output buffer.
        fix16_t x0 = INPUT_CONVERT(base[INPUT_SAMPLE_INDEX(index)]);
        fix16_t x1 = INPUT_CONVERT(base[INPUT_SAMPLE_INDEX(index + stride)]);
        fix16_t x2 = INPUT_CONVERT(base[INPUT_SAMPLE_INDEX(index + 2 * stride)]);
        fix16_t x3 = INPUT_CONVERT(base[INPUT_SAMPLE_INDEX(index + 3 * stride)]);
        real[4*i] = x0;
        real[4*i + 1] = x1;
        real[4*i + 2] = x2;
        real[4*i + 3] = x3;
    }

    int shift = 0;
    if (transform_length == 4 && !sums_fit(real, 0, 4, 0))
    {
        // The entire gain is representable for a standalone four-point transform.
        fix16_t scale = prepare_output_scale(transform_length, &shift);
        four_point_scaled(real, imag, scale);
        return;
    }

    // DC is the sum of the input samples. Save it at the first lossy block shift.
    int64_t dc;
    shift = scale_block(real, 0, transform_length, 0, &dc);
    for (i = 0; i < transform_length / 4; i++)
        four_point_dft(real + 4*i, imag + 4*i);

    for (i = 2; i < (unsigned) log_length; i++)
    {
        unsigned blocksize = 1u << i;
        shift += scale_block(real, imag, transform_length, blocksize, shift ? 0 : &dc);
        butterfly(real, imag, blocksize, transform_length / (2 * blocksize), 0);
    }

    int have_dc = shift != 0;
#ifdef OUTPUT_SCALE
    // Evaluate custom gain once, even when DC and the other bins need different exponents.
    fix16_t scale = OUTPUT_SCALE(transform_length);
    fix16_t dc_scale = scale;
    while (shift > 0 && scale >= fix16_minimum / 2 && scale <= fix16_maximum / 2)
    {
        scale *= 2;
        shift--;
    }
#else
    fix16_t scale = prepare_output_scale(transform_length, &shift);
#endif
    for (i = 0; i < transform_length; i++)
    {
        real[i] = scale_output(real[i], scale, shift);
        imag[i] = scale_output(imag[i], scale, shift);
    }
    if (have_dc)
    {
#ifndef OUTPUT_SCALE
        int dc_shift = 0;
        fix16_t dc_scale = prepare_output_scale(transform_length, &dc_shift);
        if (dc_shift < 0)
        {
#if !defined(FIXMATH_NO_ROUNDING) || defined(FIXMATH_OPTIMIZE_8BIT)
            if (int64_hi(dc) < 0)
                dc = int64_add(dc, int64_from_int32((1 << -dc_shift) - 1));
#endif
            dc = int64_shift(dc, dc_shift);
        }
#endif
        real[0] = scale_wide_output(dc, dc_scale);
    }
}

/* Just some test code
#include <stdio.h>
int main()
{
    INPUT_TYPE input[16] = {1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16};
    fix16_t real[16], imag[16];
    
    fix16_fft(input, real, imag, 16);
    
    int count = 16;
    int i;
    for (i = 0; i < count; i++)
    {
        printf("%d: %0.4f, %0.4f\n", i, fix16_to_float(real[i]), fix16_to_float(imag[i]));
    }
    return 0;
}
*/
