// The single-precision FFTW functions that UniDec uses, implemented with PocketFFT.
// Plans hold a transform's layout. PocketFFT keeps the tables for recent lengths.
#define POCKETFFT_CACHE_SIZE 32
#include "pocketfft_hdronly.h"
#include "fftw3.h"

#include <complex>
#include <cstdio>
#include <cstdlib>
#include <initializer_list>
#include <new>

typedef std::complex<float> Complex;
enum class Transform { RealToComplex, ComplexToReal, Complex };

struct udfft_plan {
    Transform type;
    bool forward;
    pocketfft::shape_t shape, axes;
    pocketfft::stride_t stride_in, stride_out;  // In bytes
    void *in, *out;
    size_t threads;
};

static const std::align_val_t ALIGNMENT{64};
static size_t planned_threads = 1;

// The distances between batches are in elements. A batch of 0 means one transform.
static fftwf_plan make_plan(Transform type, bool forward, std::initializer_list<int> lengths, void *in, void *out,
                            int batch = 0, ptrdiff_t distance_in = 0, ptrdiff_t distance_out = 0)
{
    if (batch < 0 || in == nullptr || out == nullptr) { return nullptr; }
    for (int length : lengths) { if (length <= 0) { return nullptr; } }
    try {
        const size_t offset = batch ? 1 : 0;
        const size_t rank = lengths.size() + offset;
        const ptrdiff_t size_in = type == Transform::RealToComplex ? sizeof(float) : sizeof(Complex);
        const ptrdiff_t size_out = type == Transform::ComplexToReal ? sizeof(float) : sizeof(Complex);
        udfft_plan plan{type, forward, pocketfft::shape_t(rank), {}, pocketfft::stride_t(rank),
                        pocketfft::stride_t(rank), in, out, planned_threads};
        ptrdiff_t next_in = size_in, next_out = size_out;
        for (size_t axis = rank; axis-- > offset;) {
            const size_t length = lengths.begin()[axis - offset];
            // Complex data on the last axis of a real transform holds only half of the frequencies.
            const size_t half = axis == rank - 1 ? length / 2 + 1 : length;
            plan.shape[axis] = length;
            plan.stride_in[axis] = next_in;
            plan.stride_out[axis] = next_out;
            next_in *= type == Transform::ComplexToReal ? half : length;
            next_out *= type == Transform::RealToComplex ? half : length;
        }
        if (batch) {
            plan.shape[0] = batch;
            plan.stride_in[0] = distance_in * size_in;
            plan.stride_out[0] = distance_out * size_out;
        }
        for (size_t axis = offset; axis < rank; axis++) { plan.axes.push_back(axis); }
        return new udfft_plan(plan);
    } catch (const std::exception &) {
        return nullptr;
    }
}

extern "C" {

void *fftwf_malloc(size_t size) { return ::operator new(size ? size : 1, ALIGNMENT, std::nothrow); }
void fftwf_free(void *pointer) { ::operator delete(pointer, ALIGNMENT); }

int fftwf_init_threads(void) { return 1; }
void fftwf_plan_with_nthreads(int threads) { planned_threads = threads > 0 ? threads : 1; }
void fftwf_cleanup_threads(void) { planned_threads = 1; }

fftwf_plan fftwf_plan_dft_r2c_1d(int n, float *in, fftwf_complex *out, unsigned)
{
    return make_plan(Transform::RealToComplex, true, {n}, in, out);
}

fftwf_plan fftwf_plan_dft_c2r_1d(int n, fftwf_complex *in, float *out, unsigned)
{
    return make_plan(Transform::ComplexToReal, false, {n}, in, out);
}

fftwf_plan fftwf_plan_dft_2d(int n0, int n1, fftwf_complex *in, fftwf_complex *out, int sign, unsigned)
{
    return make_plan(Transform::Complex, sign == FFTW_FORWARD, {n0, n1}, in, out);
}

fftwf_plan fftwf_plan_dft_r2c_2d(int n0, int n1, float *in, fftwf_complex *out, unsigned)
{
    return make_plan(Transform::RealToComplex, true, {n0, n1}, in, out);
}

fftwf_plan fftwf_plan_dft_c2r_2d(int n0, int n1, fftwf_complex *in, float *out, unsigned)
{
    return make_plan(Transform::ComplexToReal, false, {n0, n1}, in, out);
}

fftwf_plan fftwf_plan_dft_r2c_3d(int n0, int n1, int n2, float *in, fftwf_complex *out, unsigned)
{
    return make_plan(Transform::RealToComplex, true, {n0, n1, n2}, in, out);
}

fftwf_plan fftwf_plan_dft_c2r_3d(int n0, int n1, int n2, fftwf_complex *in, float *out, unsigned)
{
    return make_plan(Transform::ComplexToReal, false, {n0, n1, n2}, in, out);
}

// UniDec only batches contiguous 2-D transforms, so other layouts are refused.
fftwf_plan fftwf_plan_many_dft_r2c(int rank, const int *n, int howmany, float *in, const int *inembed, int istride,
                                   int idist, fftwf_complex *out, const int *onembed, int ostride, int odist, unsigned)
{
    if (rank != 2 || howmany < 1 || istride != 1 || ostride != 1 || inembed || onembed) { return nullptr; }
    return make_plan(Transform::RealToComplex, true, {n[0], n[1]}, in, out, howmany, idist, odist);
}

fftwf_plan fftwf_plan_many_dft_c2r(int rank, const int *n, int howmany, fftwf_complex *in, const int *inembed,
                                   int istride, int idist, float *out, const int *onembed, int ostride, int odist,
                                   unsigned)
{
    if (rank != 2 || howmany < 1 || istride != 1 || ostride != 1 || inembed || onembed) { return nullptr; }
    return make_plan(Transform::ComplexToReal, false, {n[0], n[1]}, in, out, howmany, idist, odist);
}

void fftwf_execute(const fftwf_plan plan)
{
    const udfft_plan &p = *plan;
    try {
        if (p.type == Transform::RealToComplex) {
            pocketfft::r2c(p.shape, p.stride_in, p.stride_out, p.axes, pocketfft::FORWARD,
                           static_cast<const float *>(p.in), static_cast<Complex *>(p.out), 1.f, p.threads);
        } else if (p.type == Transform::ComplexToReal) {
            pocketfft::c2r(p.shape, p.stride_in, p.stride_out, p.axes, pocketfft::BACKWARD,
                           static_cast<const Complex *>(p.in), static_cast<float *>(p.out), 1.f, p.threads);
        } else {
            pocketfft::c2c(p.shape, p.stride_in, p.stride_out, p.axes, p.forward,
                           static_cast<const Complex *>(p.in), static_cast<Complex *>(p.out), 1.f, p.threads);
        }
    } catch (const std::exception &error) {
        // The FFTW interface cannot report a failed transform, and continuing would give wrong results.
        std::fprintf(stderr, "Fourier transform failed: %s\n", error.what());
        std::abort();
    }
}

void fftwf_destroy_plan(fftwf_plan plan) { delete plan; }

}
