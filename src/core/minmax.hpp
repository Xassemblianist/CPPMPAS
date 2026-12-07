// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once
// The C++ selections a < b ? a : b and a > b ? a : b, and std::min / std::max, with the CPU's result on the GPU.
//
// On the CPU (x86-64, GCC -O3) a floating-point selection is the comparison and the choice it writes: gfortran's
// MIN / MAX and these conditionals compile to minsd / maxsd, which return the second (source) operand when the
// comparison is false, so a tie of +0.0 and -0.0 and a NaN operand select as the C++ conditional does. nvcc turns the
// same conditional into PTX min.f64 / max.f64 wherever it can (nvcc 12.4 and 13.0 with this build's flags, e.g.
// `x < 0. ? x : 0.` is `min.f64 %fd2, %fd1, 0d0000000000000000`): min.f64 orders -0.0 below +0.0 and returns the
// non-NaN operand, so min(-0.0, +0.0) is -0.0 on the device and +0.0 on the CPU. On the device the selection is
// therefore written in PTX: for double setp + selp, which nvcc and ptxas leave as they are (the cubins hold no DMNMX:
// tests/gpu_minmax.cu and gpu_no_fp_minmax), for float the integer-domain selection below (ptxas 13 folds a float
// setp + selp into FMNMX). Integer selections are plain C++ on both sides.
//
// From physics/cu_ntiedtke.hpp (sel_lt / sel_gt, where New Tiedtke's clamps first showed the difference), moved here
// for every scheme and the dycore.
#include <type_traits>

#include "core/backend.hpp"

namespace cppmpas {

#if defined(__CUDA_ARCH__)
namespace detail {
// float: a < b ? a : b (lt) or a > b ? a : b (gt) on the operands' bits, in the integer domain. A float setp + selp
// is not kept as written: ptxas 13.0 (sm_75, the FP32 build on a T4) folds `setp.lt.f32 p, 0, x; selp.f32 r, 0, x, p`
// and its kind into FMNMX (gpu_no_fp_minmax_fp32 counted 1667 in cppmpas_fp32_cuda; ptxas 12.4 keeps them), and
// FMNMX orders -0.0 below +0.0 and returns the non-NaN operand. CPPWRF's device selection (CPPWRF src/core/backend.hpp
// sel_bits, SHARED_WITH_CPPWRF.md): each operand's bits become a signed key, its magnitude with the sign applied
// (+0.0 and -0.0 both 0, the order of the non-NaN values kept), a NaN (magnitude above infinity's) makes the
// comparison false, and selp.b32 picks the operand's bits: b on a tie (+0.0 against -0.0) and when either is a NaN,
// as the CPU's minss / maxss and the C++ conditional. No floating-point instruction that ptxas could fold remains.
template <bool lt>
__device__ inline float sel_f32(float a, float b) {
  unsigned r;
#define CPPMPAS_SEL_BITS32(cmp)                                                                                     \
  "{\n\t.reg .b32 ma, mb, sa, sb;\n\t.reg .pred p, na, nb;\n\t"                                                 \
  "and.b32 ma, %1, 0x7fffffff;\n\tand.b32 mb, %2, 0x7fffffff;\n\t"                                                \
  "setp.gt.u32 na, ma, 0x7f800000;\n\tsetp.gt.u32 nb, mb, 0x7f800000;\n\t"                                        \
  "shr.s32 sa, %1, 31;\n\tshr.s32 sb, %2, 31;\n\t"                                                               \
  "xor.b32 ma, ma, sa;\n\tsub.s32 ma, ma, sa;\n\txor.b32 mb, mb, sb;\n\tsub.s32 mb, mb, sb;\n\t"                \
  "or.pred na, na, nb;\n\tsetp." cmp ".and.s32 p, ma, mb, !na;\n\tselp.b32 %0, %1, %2, p;\n\t}"
  if constexpr (lt)
    asm(CPPMPAS_SEL_BITS32("lt") : "=r"(r) : "r"(__float_as_uint(a)), "r"(__float_as_uint(b)));
  else
    asm(CPPMPAS_SEL_BITS32("gt") : "=r"(r) : "r"(__float_as_uint(a)), "r"(__float_as_uint(b)));
#undef CPPMPAS_SEL_BITS32
  return __uint_as_float(r);
}
}  // namespace detail
#endif

// a < b ? a : b
template <typename T>
CPPMPAS_HD inline T sel_lt(T a, T b) {
#if defined(__CUDA_ARCH__)
  if constexpr (std::is_same_v<T, double>) {
    double r;
    asm("{\n\t.reg .pred p;\n\tsetp.lt.f64 p, %1, %2;\n\tselp.f64 %0, %1, %2, p;\n\t}" : "=d"(r) : "d"(a), "d"(b));
    return r;
  } else if constexpr (std::is_same_v<T, float>) {
    return detail::sel_f32<true>(a, b);
  } else {
    return a < b ? a : b;
  }
#else
  return a < b ? a : b;
#endif
}
// a > b ? a : b
template <typename T>
CPPMPAS_HD inline T sel_gt(T a, T b) {
#if defined(__CUDA_ARCH__)
  if constexpr (std::is_same_v<T, double>) {
    double r;
    asm("{\n\t.reg .pred p;\n\tsetp.gt.f64 p, %1, %2;\n\tselp.f64 %0, %1, %2, p;\n\t}" : "=d"(r) : "d"(a), "d"(b));
    return r;
  } else if constexpr (std::is_same_v<T, float>) {
    return detail::sel_f32<false>(a, b);
  } else {
    return a > b ? a : b;
  }
#else
  return a > b ? a : b;
#endif
}
// a < b and a > b, for a comparison that nvcc must not merge with another one: nvcc 13.0 for sm_120 compiles
// `x < c || y < c` to min.f64(x, y) < c and `x > c || y > c` to max.f64(x, y) > c (also across the iterations of an
// unrolled `if (x > c) flag = true;` loop), which gpu_no_fp_minmax refuses; sm_80 keeps the two comparisons. The
// result is the C++ comparison's (false on a NaN operand) on the CPU and the GPU alike: setp + selp of the predicate.
template <typename T>
CPPMPAS_HD inline bool cmp_lt(T a, T b) {
#if defined(__CUDA_ARCH__)
  if constexpr (std::is_same_v<T, double>) {
    unsigned r;
    asm("{\n\t.reg .pred p;\n\tsetp.lt.f64 p, %1, %2;\n\tselp.u32 %0, 1, 0, p;\n\t}" : "=r"(r) : "d"(a), "d"(b));
    return r != 0;
  } else if constexpr (std::is_same_v<T, float>) {
    unsigned r;
    asm("{\n\t.reg .pred p;\n\tsetp.lt.f32 p, %1, %2;\n\tselp.u32 %0, 1, 0, p;\n\t}" : "=r"(r) : "f"(a), "f"(b));
    return r != 0;
  } else {
    return a < b;
  }
#else
  return a < b;
#endif
}
template <typename T>
CPPMPAS_HD inline bool cmp_gt(T a, T b) {
  return cmp_lt(b, a);
}
// CPPMPAS_LT32(a, b), CPPMPAS_GT32, CPPMPAS_LE32, CPPMPAS_GE32: a < b, a > b, a <= b, a >= b where the comparison
// decides a selection written in C++ (`if (x >= c) x = c;`, `c > x ? c : x`, `(-(y)) >= 0. ? 0. : y`). ptxas 13 for
// sm_120 (13.0.88 and 13.1.115) folds such a float setp + selp, or the branch around a move, into FMNMX / FMNMX.NAN
// where sm_75 keeps it, and nvcc merges `x > 0 || y > 0` into max.f32(x, y) > 0 (gpu_no_fp_minmax_fp32 counted 1
// max.f32 and 389 FMNMX in the FP32 sm_120 build): FMNMX orders -0.0 below +0.0 and returns the non-NaN operand. In
// the FP32 device code (CPPMPAS_SINGLE_PRECISION on the device) a float comparison is made in the integer domain, on
// sel_f32's keys (+0.0 and -0.0 equal, false when either is a NaN), and gives a 0 / 1 integer, so ptxas only sees an
// integer predicate before the selection; the result is the C++ operator's. Everywhere else the macros are the
// operator itself, so the FP64 device code and every host build compile the same expression as before (a function
// in their place already changes nvcc's FP64 PTX: an inverted setp with swapped selp operands).
#if defined(__CUDA_ARCH__) && defined(CPPMPAS_SINGLE_PRECISION)
namespace detail {
template <int op>  // 0 lt, 1 gt, 2 le, 3 ge
__device__ inline bool cmp_f32(float a, float b) {
  unsigned r;
#define CPPMPAS_CMP_BITS32(cmp)                                                                                     \
  "{\n\t.reg .b32 ma, mb, sa, sb;\n\t.reg .pred p, na, nb;\n\t"                                                 \
  "and.b32 ma, %1, 0x7fffffff;\n\tand.b32 mb, %2, 0x7fffffff;\n\t"                                                \
  "setp.gt.u32 na, ma, 0x7f800000;\n\tsetp.gt.u32 nb, mb, 0x7f800000;\n\t"                                        \
  "shr.s32 sa, %1, 31;\n\tshr.s32 sb, %2, 31;\n\t"                                                               \
  "xor.b32 ma, ma, sa;\n\tsub.s32 ma, ma, sa;\n\txor.b32 mb, mb, sb;\n\tsub.s32 mb, mb, sb;\n\t"                \
  "or.pred na, na, nb;\n\tsetp." cmp ".and.s32 p, ma, mb, !na;\n\tselp.u32 %0, 1, 0, p;\n\t}"
  if constexpr (op == 0)
    asm(CPPMPAS_CMP_BITS32("lt") : "=r"(r) : "r"(__float_as_uint(a)), "r"(__float_as_uint(b)));
  else if constexpr (op == 1)
    asm(CPPMPAS_CMP_BITS32("gt") : "=r"(r) : "r"(__float_as_uint(a)), "r"(__float_as_uint(b)));
  else if constexpr (op == 2)
    asm(CPPMPAS_CMP_BITS32("le") : "=r"(r) : "r"(__float_as_uint(a)), "r"(__float_as_uint(b)));
  else
    asm(CPPMPAS_CMP_BITS32("ge") : "=r"(r) : "r"(__float_as_uint(a)), "r"(__float_as_uint(b)));
#undef CPPMPAS_CMP_BITS32
  return r != 0;
}
// both operands float: the integer-domain comparison; any other pair (a double in the FP32 build): the operator
template <int op, class A, class B>
__device__ inline bool cmp32(A a, B b) {
  if constexpr (std::is_same_v<A, float> && std::is_same_v<B, float>) {
    return cmp_f32<op>(a, b);
  } else if constexpr (op == 0) {
    return a < b;
  } else if constexpr (op == 1) {
    return a > b;
  } else if constexpr (op == 2) {
    return a <= b;
  } else {
    return a >= b;
  }
}
}  // namespace detail
#define CPPMPAS_LT32(a, b) (::cppmpas::detail::cmp32<0>((a), (b)))
#define CPPMPAS_GT32(a, b) (::cppmpas::detail::cmp32<1>((a), (b)))
#define CPPMPAS_LE32(a, b) (::cppmpas::detail::cmp32<2>((a), (b)))
#define CPPMPAS_GE32(a, b) (::cppmpas::detail::cmp32<3>((a), (b)))
#else
#define CPPMPAS_LT32(a, b) ((a) < (b))
#define CPPMPAS_GT32(a, b) ((a) > (b))
#define CPPMPAS_LE32(a, b) ((a) <= (b))
#define CPPMPAS_GE32(a, b) ((a) >= (b))
#endif
// std::min(a, b) and std::max(a, b) (libstdc++ bits/stl_algobase.h: b < a ? b : a and a < b ? b : a)
template <typename T>
CPPMPAS_HD inline T sel_min(T a, T b) {
  return sel_lt(b, a);
}
template <typename T>
CPPMPAS_HD inline T sel_max(T a, T b) {
  return sel_gt(b, a);
}

}  // namespace cppmpas
