/*
 * _well19937c - CPython extension implementing a bit-exact port of
 * Apache Commons Math 3 Well19937c (as used by
 * org.apache.commons.math3.random.Well19937c).
 *
 * Reproduced behaviour:
 *   - AbstractWell.setSeed(int[])  (sign-extended 64-bit arithmetic)
 *   - next(int bits) = z4 >>> (32 - bits)
 *   - nextDouble()   = ((next(26) << 26) | next(26)) * 2^-52
 *   - nextGaussian() = Box-Muller with cached sin component
 *
 * The WELL19937c recurrence/tempering itself is implemented directly, so the
 * module has no Boost dependency.
 */

#define PY_SSIZE_T_CLEAN
#include <Python.h>

#include <math.h>
#include <stdint.h>
#include <string.h>

#include "ln_mant_table.h"

#define WELL_R 624u

/* WELL19937c parameters (well19937a_base + matsumoto_kurita_tempering) */
#define WELL_M1 70u
#define WELL_M2 179u
#define WELL_M3 449u

#define UPPER_MASK 0x80000000u
#define LOWER_MASK 0x7FFFFFFFu

#define TEMPER_A 0xE46E1700u
#define TEMPER_B 0x9B868000u

#define TWO_PI 6.283185307179586

/* ------------------------------------------------------------------ */
/* Port of org.apache.commons.math3.util.FastMath.sin / .cos           */
/*                                                                     */
/* commons-math3 does not use libm for the Box-Muller trig calls: its  */
/* FastMath.sin differs from libm sin by 1 ULP for ~0.1% of inputs,    */
/* which would make those Gaussian values differ in the last bit.      */
/* The implementation below is a line-by-line port so results are      */
/* bit-identical to the Java library.                                  */
/* ------------------------------------------------------------------ */

#define HEX_40000000 1073741824.0 /* 2^30 */

static const double EIGHTHS[14] = {
    0, 0.125, 0.25, 0.375, 0.5, 0.625, 0.75, 0.875,
    1.0, 1.125, 1.25, 1.375, 1.5, 1.625
};

static const double SINE_TABLE_A[14] = {
    +0.0, +0.1246747374534607, +0.24740394949913025, +0.366272509098053,
    +0.4794255495071411, +0.5850973129272461, +0.6816387176513672,
    +0.7675435543060303, +0.8414709568023682, +0.902267575263977,
    +0.9489846229553223, +0.9808930158615112, +0.9974949359893799,
    +0.9985313415527344
};

static const double SINE_TABLE_B[14] = {
    +0.0, -4.068233003401932E-9, +9.755392680573412E-9,
    +1.9987994582857286E-8, -1.0902938113007961E-8, -3.9986783938944604E-8,
    +4.23719669792332E-8, -5.207000323380292E-8, +2.800552834259E-8,
    +1.883511811213715E-8, -3.5997360512765566E-9, +4.116164446561962E-8,
    +5.0614674548127384E-8, -1.0129027912496858E-9
};

static const double COSINE_TABLE_A[14] = {
    +1.0, +0.9921976327896118, +0.9689123630523682, +0.9305076599121094,
    +0.8775825500488281, +0.8109631538391113, +0.7316888570785522,
    +0.6409968137741089, +0.5403022766113281, +0.4311765432357788,
    +0.3153223395347595, +0.19454771280288696, +0.07073719799518585,
    -0.05417713522911072
};

static const double COSINE_TABLE_B[14] = {
    +0.0, +3.4439717236742845E-8, +5.865827662008209E-8,
    -3.7999795083850525E-8, +1.184154459111628E-8, -3.43338934259355E-8,
    +1.1795268640216787E-8, +4.438921624363781E-8, +2.925681159240093E-8,
    -2.6437112632041807E-8, +2.2860509143963117E-8, -4.813899778443457E-9,
    +3.6725170580355583E-9, +2.0217439756338078E-10
};

static double poly_sine(double x)
{
    const double x2 = x * x;
    double p = 2.7553817452272217E-6;
    p = p * x2 + -1.9841269659586505E-4;
    p = p * x2 + 0.008333333333329196;
    p = p * x2 + -0.16666666666666666;
    p = p * x2 * x;
    return p;
}

static double poly_cosine(double x)
{
    const double x2 = x * x;
    double p = 2.479773539153719E-5;
    p = p * x2 + -0.0013888888689039883;
    p = p * x2 + 0.041666666666621166;
    p = p * x2 + -0.49999999999999994;
    p *= x2;
    return p;
}

static double sin_q(double xa, double xb)
{
    const int idx = (int)((xa * 8.0) + 0.5);
    const double epsilon = xa - EIGHTHS[idx];

    const double sintA = SINE_TABLE_A[idx];
    const double sintB = SINE_TABLE_B[idx];
    const double costA = COSINE_TABLE_A[idx];
    const double costB = COSINE_TABLE_B[idx];

    double sinEpsA = epsilon;
    double sinEpsB = poly_sine(epsilon);
    const double cosEpsA = 1.0;
    const double cosEpsB = poly_cosine(epsilon);

    const double temp = sinEpsA * HEX_40000000;
    const double temp2 = (sinEpsA + temp) - temp;
    sinEpsB += sinEpsA - temp2;
    sinEpsA = temp2;

    double a = 0;
    double b = 0;

    double t = sintA;
    double c = a + t;
    double d = -(c - a - t);
    a = c;
    b += d;

    t = costA * sinEpsA;
    c = a + t;
    d = -(c - a - t);
    a = c;
    b += d;

    b = b + sintA * cosEpsB + costA * sinEpsB;
    b = b + sintB + costB * sinEpsA + sintB * cosEpsB + costB * sinEpsB;

    if (xb != 0.0) {
        t = ((costA + costB) * (cosEpsA + cosEpsB) -
             (sintA + sintB) * (sinEpsA + sinEpsB)) * xb;
        c = a + t;
        d = -(c - a - t);
        a = c;
        b += d;
    }

    return a + b;
}

static double cos_q(double xa, double xb)
{
    const double pi2a = 1.5707963267948966;
    const double pi2b = 6.123233995736766E-17;

    const double a = pi2a - xa;
    double b = -(a - pi2a + xa);
    b += pi2b - xb;

    return sin_q(a, b);
}

/* CodyWaite argument reduction */
static void cody_waite_reduce(double xa, int* outK, double* outA, double* outB)
{
    int k = (int)(xa * 0.6366197723675814);
    double remA;
    double remB;

    for (;;) {
        double a = -k * 1.570796251296997;
        remA = xa + a;
        remB = -(remA - xa - a);

        a = -k * 7.549789948768648E-8;
        {
            const double b = remA;
            remA = a + b;
            remB += -(remA - b - a);
        }

        a = -k * 6.123233995736766E-17;
        {
            const double b = remA;
            remA = a + b;
            remB += -(remA - b - a);
        }

        if (remA > 0)
            break;

        --k;
    }

    *outK = k;
    *outA = remA;
    *outB = remB;
}

static double fast_sin(double x)
{
    int negative = 0;
    int quadrant = 0;
    double xa;
    double xb = 0.0;

    xa = x;
    if (x < 0) {
        negative = 1;
        xa = -xa;
    }

    if (xa == 0.0) {
        uint64_t bits;
        memcpy(&bits, &x, sizeof bits);
        return ((int64_t)bits < 0) ? -0.0 : 0.0;
    }

    if (xa != xa || isinf(xa))
        return NAN;

    if (xa > 3294198.0) {
        /* beyond Cody-Waite range: needs Payne-Hanek. Unreachable for
         * Box-Muller input in [0, 2*pi); fall back to libm. */
        return sin(x);
    }
    if (xa > 1.5707963267948966) {
        int k;
        double ra, rb;
        cody_waite_reduce(xa, &k, &ra, &rb);
        quadrant = k & 3;
        xa = ra;
        xb = rb;
    }

    if (negative)
        quadrant ^= 2;

    switch (quadrant) {
        case 0: return sin_q(xa, xb);
        case 1: return cos_q(xa, xb);
        case 2: return -sin_q(xa, xb);
        case 3: return -cos_q(xa, xb);
        default: return NAN;
    }
}

static double fast_cos(double x)
{
    int quadrant = 0;
    double xa = x;
    double xb = 0.0;

    if (x < 0)
        xa = -xa;

    if (xa != xa || isinf(xa))
        return NAN;

    if (xa > 3294198.0) {
        return cos(x);
    }
    if (xa > 1.5707963267948966) {
        int k;
        double ra, rb;
        cody_waite_reduce(xa, &k, &ra, &rb);
        quadrant = k & 3;
        xa = ra;
        xb = rb;
    }

    switch (quadrant) {
        case 0: return cos_q(xa, xb);
        case 1: return -sin_q(xa, xb);
        case 2: return -cos_q(xa, xb);
        case 3: return sin_q(xa, xb);
        default: return NAN;
    }
}

typedef struct {
    PyObject_HEAD
    uint32_t state[WELL_R];
    uint32_t index;        /* always < WELL_R */
    double cached;         /* NaN == empty, like commons-math cachedGaussian */
} WellObject;

/* ------------------------------------------------------------------ */
/* core generator                                                      */
/* ------------------------------------------------------------------ */

/* Java-compatible seeding: AbstractWell.setSeed(int[]) with a 1-element seed.
 * The previous state word is a signed int widened to long, so the xor/shift
 * happen on sign-extended 64-bit values (this is what makes it differ from
 * boost::random::well19937c's unsigned 32-bit seeding). */
static void well_seed_java(WellObject* self, int32_t seed)
{
    uint32_t* v = self->state;
    v[0] = (uint32_t)seed;
    for (uint32_t i = 1; i < WELL_R; ++i) {
        const int32_t prev = (int32_t)v[i - 1];
        const int64_t l = (int64_t)prev;
        const int64_t t = l ^ (l >> 30);
        const int64_t prod = 1812433253LL * t + (int64_t)i;
        v[i] = (uint32_t)(prod & 0xFFFFFFFFLL);
    }
    self->index = 0;
    self->cached = NAN;
}

/* ------------------------------------------------------------------ */
/* Port of org.apache.commons.math3.util.FastMath.log                  */
/* ------------------------------------------------------------------ */

#define LN_2_A 0.693147063255310059
#define LN_2_B 1.17304635250823482e-7
#define TWO_POWER_52 4503599627370496.0

/* Coefficients for log, when input 0.99 < x < 1.01 */
static const double LN_QUICK_COEF[9][2] = {
    {1.0, 5.669184079525E-24},
    {-0.25, -0.25},
    {0.3333333134651184, 1.986821492305628E-8},
    {-0.25, -6.663542893624021E-14},
    {0.19999998807907104, 1.1921056801463227E-8},
    {-0.1666666567325592, -7.800414592973399E-9},
    {0.1428571343421936, 5.650007086920087E-9},
    {-0.12502530217170715, -7.44321345601866E-11},
    {0.11113807559013367, 9.219544613762692E-9},
};

static double fast_log(double x)
{
    uint64_t bits;
    int exp;
    double a, b, c, d;

    if (x == 0)
        return -INFINITY;

    memcpy(&bits, &x, sizeof bits);

    /* negative input or NaN */
    if (((bits & 0x8000000000000000ULL) != 0 || x != x) && x != 0.0)
        return NAN;

    if (isinf(x))
        return INFINITY;

    exp = (int)(bits >> 52) - 1023;

    if ((bits & 0x7ff0000000000000ULL) == 0) {
        /* subnormal */
        bits <<= 1;
        while ((bits & 0x0010000000000000ULL) == 0) {
            --exp;
            bits <<= 1;
        }
    }

    if ((exp == -1 || exp == 0) && x < 1.01 && x > 0.99) {
        /* The normal method does not work well in [0.99, 1.01]; use a
         * straight polynomial expansion in higher precision. */
        double xa = x - 1.0;
        double xb = xa - x + 1.0;
        double tmp = xa * HEX_40000000;
        double aa = xa + tmp - tmp;
        double ab = xa - aa;
        xa = aa;
        xb = ab;

        {
            const double* lnCoef_last = LN_QUICK_COEF[8];
            double ya = lnCoef_last[0];
            double yb = lnCoef_last[1];
            int i;

            for (i = 7; i >= 0; i--) {
                aa = ya * xa;
                ab = ya * xb + yb * xa + yb * xb;
                tmp = aa * HEX_40000000;
                ya = aa + tmp - tmp;
                yb = aa - ya + ab;

                {
                    const double* lnCoef_i = LN_QUICK_COEF[i];
                    aa = ya + lnCoef_i[0];
                    ab = yb + lnCoef_i[1];
                    tmp = aa * HEX_40000000;
                    ya = aa + tmp - tmp;
                    yb = aa - ya + ab;
                }
            }

            aa = ya * xa;
            ab = ya * xb + yb * xa + yb * xb;
            tmp = aa * HEX_40000000;
            ya = aa + tmp - tmp;
            yb = aa - ya + ab;

            return ya + yb;
        }
    }

    {
        const double* lnm = LN_MANT[(int)((bits & 0x000ffc0000000000ULL) >> 42)];
        const double epsilon =
            (double)(bits & 0x3ffffffffffULL) /
            (TWO_POWER_52 + (double)(bits & 0x000ffc0000000000ULL));

        double lnza;
        const double lnzb = 0.0;

        /* Remez polynomial, standard double precision */
        lnza = -0.16624882440418567;
        lnza = lnza * epsilon + 0.19999954120254515;
        lnza = lnza * epsilon + -0.2499999997677497;
        lnza = lnza * epsilon + 0.3333333333332802;
        lnza = lnza * epsilon + -0.5;
        lnza = lnza * epsilon + 1.0;
        lnza *= epsilon;

        a = LN_2_A * exp;
        b = 0.0;

        c = a + lnm[0];
        d = -(c - a - lnm[0]);
        a = c;
        b += d;

        c = a + lnza;
        d = -(c - a - lnza);
        a = c;
        b += d;

        c = a + LN_2_B * exp;
        d = -(c - a - LN_2_B * exp);
        a = c;
        b += d;

        c = a + lnm[1];
        d = -(c - a - lnm[1]);
        a = c;
        b += d;

        c = a + lnzb;
        d = -(c - a - lnzb);
        a = c;
        b += d;

        return a + b;
    }
}

static inline uint32_t well_next_raw(WellObject* self)
{
    uint32_t* v = self->state;
    const uint32_t i = self->index;
    const uint32_t k = (i + WELL_R - 1u) % WELL_R;   /* mod(i + r - 1) */
    const uint32_t l = (i + WELL_R - 2u) % WELL_R;   /* mod(i + r - 2) */
    const uint32_t im1 = (i + WELL_M1) % WELL_R;
    const uint32_t im2 = (i + WELL_M2) % WELL_R;
    const uint32_t im3 = (i + WELL_M3) % WELL_R;

    const uint32_t z0 = (v[k] & UPPER_MASK) | (v[l] & LOWER_MASK);
    /* T0=M3<-25>, T1=M3<27> */
    const uint32_t z1 = (v[i] ^ (v[i] << 25)) ^ (v[im1] ^ (v[im1] >> 27));
    /* T2=M2<9>, T3=M3<1> */
    const uint32_t z2 = (v[im2] >> 9) ^ (v[im3] ^ (v[im3] >> 1));
    const uint32_t z3 = z1 ^ z2;
    /* T4=M1, T5=M3<-9>, T6=M3<-21>, T7=M3<21> */
    uint32_t z4 = z0
                ^ (z1 ^ (z1 << 9))
                ^ (z2 ^ (z2 << 21))
                ^ (z3 ^ (z3 >> 21));

    v[i] = z3;
    v[k] = z4;
    self->index = k;

    /* matsumoto_kurita_tempering<0xE46E1700, 0x9B868000> */
    z4 ^= (z4 << 7) & TEMPER_A;
    z4 ^= (z4 << 15) & TEMPER_B;
    return z4;
}

/* next(26) == z4 >>> 6 */
static inline uint32_t well_next26(WellObject* self)
{
    return well_next_raw(self) >> 6;
}

static inline double well_next_double(WellObject* self)
{
    const int64_t hi = (int64_t)well_next26(self) << 26;
    const int64_t lo = (int64_t)well_next26(self);
    return (double)(hi | lo) * 2.220446049250313e-16;   /* 2^-52 */
}

static inline double well_next_gaussian(WellObject* self)
{
    if (isnan(self->cached)) {
        const double v1 = well_next_double(self);
        const double v2 = well_next_double(self);
        const double s = TWO_PI * v1;
        const double norm = sqrt(-2.0 * fast_log(v2));
        self->cached = norm * fast_sin(s);
        return norm * fast_cos(s);
    }
    {
        const double d = self->cached;
        self->cached = NAN;
        return d;
    }
}

/* ------------------------------------------------------------------ */
/* Python object                                                       */
/* ------------------------------------------------------------------ */

static int Well_init(WellObject* self, PyObject* args, PyObject* kwds)
{
    static char* kwlist[] = {"seed", NULL};
    long seed = 0;
    if (!PyArg_ParseTupleAndKeywords(args, kwds, "|l", kwlist, &seed))
        return -1;
    well_seed_java(self, (int32_t)seed);
    return 0;
}

static PyObject* Well_seed(WellObject* self, PyObject* args)
{
    long seed = 0;
    if (!PyArg_ParseTuple(args, "l", &seed))
        return NULL;
    well_seed_java(self, (int32_t)seed);
    Py_RETURN_NONE;
}

static PyObject* Well_next_raw(WellObject* self, PyObject* Py_UNUSED(ignored))
{
    return PyLong_FromUnsignedLong((unsigned long)well_next_raw(self));
}

static PyObject* Well_next_double(WellObject* self, PyObject* Py_UNUSED(ignored))
{
    return PyFloat_FromDouble(well_next_double(self));
}

static PyObject* Well_next_gaussian(WellObject* self, PyObject* Py_UNUSED(ignored))
{
    return PyFloat_FromDouble(well_next_gaussian(self));
}

static PyObject* Well_get_state(WellObject* self, PyObject* Py_UNUSED(ignored))
{
    PyObject* bytes = PyBytes_FromStringAndSize((const char*)self->state,
                                                (Py_ssize_t)sizeof(self->state));
    if (!bytes)
        return NULL;
    return Py_BuildValue("(Nk)", bytes, (unsigned long)self->index);
}

static PyObject* Well_set_state(WellObject* self, PyObject* args)
{
    const char* buf;
    Py_ssize_t len;
    unsigned long index;
    if (!PyArg_ParseTuple(args, "y#k", &buf, &len, &index))
        return NULL;
    if ((size_t)len != sizeof(self->state)) {
        PyErr_Format(PyExc_ValueError, "state must be %zu bytes, got %zd",
                     sizeof(self->state), len);
        return NULL;
    }
    if (index >= WELL_R) {
        PyErr_SetString(PyExc_ValueError, "index out of range");
        return NULL;
    }
    memcpy(self->state, buf, sizeof(self->state));
    self->index = (uint32_t)index;
    self->cached = NAN;
    Py_RETURN_NONE;
}

/* Obtain a writable, C-contiguous buffer of `itemsize` bytes per element. */
static int get_out_buffer(PyObject* obj, Py_buffer* view, Py_ssize_t itemsize,
                          const char* fmt)
{
    if (PyObject_GetBuffer(obj, view, PyBUF_WRITABLE | PyBUF_C_CONTIGUOUS | PyBUF_FORMAT) < 0)
        return -1;

    if (view->itemsize != itemsize) {
        PyErr_Format(PyExc_TypeError, "buffer itemsize must be %zd, got %zd",
                     itemsize, view->itemsize);
        PyBuffer_Release(view);
        return -1;
    }
    if (view->format != NULL && fmt != NULL && strcmp(view->format, fmt) != 0) {
        PyErr_Format(PyExc_TypeError, "buffer format must be '%s', got '%s'",
                     fmt, view->format);
        PyBuffer_Release(view);
        return -1;
    }
    return 0;
}

static PyObject* Well_fill_raw(WellObject* self, PyObject* args)
{
    PyObject* obj;
    Py_buffer view;
    if (!PyArg_ParseTuple(args, "O", &obj))
        return NULL;
    if (get_out_buffer(obj, &view, 4, NULL) < 0)
        return NULL;

    {
        uint32_t* p = (uint32_t*)view.buf;
        const Py_ssize_t n = view.len / 4;
        Py_ssize_t i;
        Py_BEGIN_ALLOW_THREADS
        for (i = 0; i < n; ++i)
            p[i] = well_next_raw(self);
        Py_END_ALLOW_THREADS
    }

    PyBuffer_Release(&view);
    Py_RETURN_NONE;
}

static PyObject* Well_fill_double(WellObject* self, PyObject* args)
{
    PyObject* obj;
    Py_buffer view;
    if (!PyArg_ParseTuple(args, "O", &obj))
        return NULL;
    if (get_out_buffer(obj, &view, 8, "d") < 0)
        return NULL;

    {
        double* p = (double*)view.buf;
        const Py_ssize_t n = view.len / 8;
        Py_ssize_t i;
        Py_BEGIN_ALLOW_THREADS
        for (i = 0; i < n; ++i)
            p[i] = well_next_double(self);
        Py_END_ALLOW_THREADS
    }

    PyBuffer_Release(&view);
    Py_RETURN_NONE;
}

static PyObject* Well_fill_gaussian(WellObject* self, PyObject* args)
{
    PyObject* obj;
    Py_buffer view;
    if (!PyArg_ParseTuple(args, "O", &obj))
        return NULL;
    if (get_out_buffer(obj, &view, 8, "d") < 0)
        return NULL;

    {
        double* p = (double*)view.buf;
        const Py_ssize_t n = view.len / 8;
        Py_ssize_t i;
        Py_BEGIN_ALLOW_THREADS
        for (i = 0; i < n; ++i)
            p[i] = well_next_gaussian(self);
        Py_END_ALLOW_THREADS
    }

    PyBuffer_Release(&view);
    Py_RETURN_NONE;
}

static PyObject* Well_copy(WellObject* self, PyObject* Py_UNUSED(ignored))
{
    WellObject* copy = (WellObject*)Py_TYPE(self)->tp_alloc(Py_TYPE(self), 0);
    if (!copy)
        return NULL;
    memcpy(copy->state, self->state, sizeof(self->state));
    copy->index = self->index;
    copy->cached = self->cached;
    return (PyObject*)copy;
}

static void Well_dealloc(WellObject* self)
{
    Py_TYPE(self)->tp_free((PyObject*)self);
}

static PyMethodDef Well_methods[] = {
    {"seed",          (PyCFunction)Well_seed,          METH_VARARGS, "Reseed like new Well19937c(seed)."},
    {"next_raw",      (PyCFunction)Well_next_raw,      METH_NOARGS,  "Next raw 32-bit output (unsigned)."},
    {"next_double",   (PyCFunction)Well_next_double,   METH_NOARGS,  "Next Java-compatible double in [0,1)."},
    {"next_gaussian", (PyCFunction)Well_next_gaussian, METH_NOARGS,  "Next Java-compatible standard normal."},
    {"fill_raw",      (PyCFunction)Well_fill_raw,      METH_VARARGS, "Fill a writable uint32 buffer."},
    {"fill_double",   (PyCFunction)Well_fill_double,   METH_VARARGS, "Fill a writable float64 buffer."},
    {"fill_gaussian", (PyCFunction)Well_fill_gaussian, METH_VARARGS, "Fill a writable float64 buffer with normals."},
    {"get_state",     (PyCFunction)Well_get_state,     METH_NOARGS,  "Return (state_bytes, index)."},
    {"set_state",     (PyCFunction)Well_set_state,     METH_VARARGS, "Restore (state_bytes, index)."},
    {"copy",          (PyCFunction)Well_copy,          METH_NOARGS,  "Return an independent copy."},
    {NULL, NULL, 0, NULL}
};

static PyTypeObject WellType = {
    PyVarObject_HEAD_INIT(NULL, 0)
    .tp_name      = "well19937c._well19937c.Well19937c",
    .tp_basicsize = sizeof(WellObject),
    .tp_dealloc   = (destructor)Well_dealloc,
    .tp_flags     = Py_TPFLAGS_DEFAULT | Py_TPFLAGS_BASETYPE,
    .tp_doc       = "Bit-exact port of Apache Commons Math 3 Well19937c.",
    .tp_methods   = Well_methods,
    .tp_init      = (initproc)Well_init,
    .tp_new       = PyType_GenericNew,
};

static struct PyModuleDef wellmodule = {
    PyModuleDef_HEAD_INIT,
    "_well19937c",
    "Bit-exact port of Apache Commons Math 3 Well19937c.",
    -1,
    NULL
};

PyMODINIT_FUNC PyInit__well19937c(void)
{
    PyObject* m;
    if (PyType_Ready(&WellType) < 0)
        return NULL;

    m = PyModule_Create(&wellmodule);
    if (!m)
        return NULL;

    Py_INCREF(&WellType);
    if (PyModule_AddObject(m, "Well19937c", (PyObject*)&WellType) < 0) {
        Py_DECREF(&WellType);
        Py_DECREF(m);
        return NULL;
    }
    return m;
}
