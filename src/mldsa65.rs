//! Exact NIST FIPS 204 ML-DSA-65 (Dilithium3) implementation in pure, zero-dependency Rust.
//!
//! Parameters (FIPS 204 Table 1 & Table 2):
//! - q = 8,380,417 (2^23 - 2^13 + 1)
//! - n = 256
//! - k = 6, l = 5
//! - d = 13, tau = 49, lambda = 192 (c_tilde = 48 bytes)
//! - eta = 4, gamma1 = 2^19, gamma2 = (q - 1) / 32 = 261,888
//! - beta = tau * eta = 196, omega = 55
//! - PK_BYTES = 1,952, SK_BYTES = 4,032, SIG_BYTES = 3,309
//!
//! Includes exact Montgomery arithmetic (`QINV = 58_728_449`), scalar NTT/INTT,
//! and bit-for-bit identical x86_64 AVX2 SIMD NTT/INTT (`#[target_feature(enable = "avx2")]`).

use crate::keccak::{Shake128, Shake256};

pub const Q: i32 = 8_380_417;
pub const QINV: i32 = 58_728_449; // q^(-1) mod 2^32
pub const N: usize = 256;
pub const D: usize = 13;
pub const K: usize = 6;
pub const L: usize = 5;
pub const ETA: i32 = 4;
pub const TAU: usize = 49;
pub const BETA: i32 = 196;
pub const GAMMA1: i32 = 1 << 19; // 524_288
pub const GAMMA2: i32 = (Q - 1) / 32; // 261_888
pub const OMEGA: usize = 55;
pub const CTILDE_BYTES: usize = 48; // lambda / 4 = 192 / 4

pub const SEED_BYTES: usize = 32;
pub const CRH_BYTES: usize = 64;
pub const TR_BYTES: usize = 64;
pub const RNDBYTES: usize = 32;

pub const POLYT1_PACKED_BYTES: usize = 320;
pub const POLYT0_PACKED_BYTES: usize = 416;
pub const POLYETA_PACKED_BYTES: usize = 128;
pub const POLYZ_PACKED_BYTES: usize = 640;
pub const POLYW1_PACKED_BYTES: usize = 128;
pub const POLYVECH_PACKED_BYTES: usize = OMEGA + K;

pub const PK_BYTES: usize = SEED_BYTES + K * POLYT1_PACKED_BYTES; // 1952
pub const SK_BYTES: usize = 2 * SEED_BYTES
    + TR_BYTES
    + L * POLYETA_PACKED_BYTES
    + K * POLYETA_PACKED_BYTES
    + K * POLYT0_PACKED_BYTES; // 4032
pub const SIG_BYTES: usize = CTILDE_BYTES + L * POLYZ_PACKED_BYTES + POLYVECH_PACKED_BYTES; // 3309

/// Montgomery factor for INTT: 256^(-1) * 2^64 mod q = 41978.
const INTT_F: i32 = 41_978;

/// Compile-time generation of the exact FIPS 204 / Dilithium NTT zeta table in Montgomery form.
const fn build_zetas() -> [i32; N] {
    let mut table = [0i32; N];
    let q = Q as i64;
    let r = (1i64 << 32) % q;
    let mut k = 1usize;
    while k < N {
        // 8-bit reversal of k
        let mut br = 0u32;
        let mut x = k as u32;
        let mut b = 0;
        while b < 8 {
            br = (br << 1) | (x & 1);
            x >>= 1;
            b += 1;
        }
        // pow_mod(1753, br, Q)
        let mut base = 1753i64;
        let mut exp = br;
        let mut acc = 1i64;
        while exp > 0 {
            if (exp & 1) != 0 {
                acc = (acc * base) % q;
            }
            base = (base * base) % q;
            exp >>= 1;
        }
        let mut val = (acc * r) % q;
        if val > q / 2 {
            val -= q;
        }
        table[k] = val as i32;
        k += 1;
    }
    table
}

pub const ZETAS: [i32; N] = build_zetas();

/// Exact Montgomery reduction: computes `a * 2^(-32) mod Q` in `(-Q, Q)`.
#[inline(always)]
pub fn montgomery_reduce(a: i64) -> i32 {
    let t = (a as i32).wrapping_mul(QINV);
    ((a - (t as i64) * (Q as i64)) >> 32) as i32
}

/// Centered reduction mod Q (maps any `i32` into `(-Q/2, Q/2]`, with `-2^31` safe).
#[inline(always)]
pub fn reduce32(a: i32) -> i32 {
    let t = (a + (1 << 22)) >> 23;
    a - t * Q
}

/// Adds Q if `a < 0` in constant time.
#[inline(always)]
pub fn caddq(a: i32) -> i32 {
    a + ((a >> 31) & Q)
}

/// Maps `a` to standard representative in `[0, Q - 1]`.
#[inline(always)]
pub fn freeze(a: i32) -> i32 {
    caddq(reduce32(a))
}

/// Exact scalar forward NTT (Cooley-Tukey, FIPS 204 Algorithm 41).
pub fn ntt_scalar(a: &mut [i32; N]) {
    let mut k = 0usize;
    let mut len = 128usize;
    while len >= 1 {
        let mut start = 0usize;
        while start < N {
            k += 1;
            let zeta = ZETAS[k] as i64;
            let mut j = start;
            while j < start + len {
                let t = montgomery_reduce(zeta * (a[j + len] as i64));
                a[j + len] = a[j] - t;
                a[j] = a[j] + t;
                j += 1;
            }
            start = j + len;
        }
        len >>= 1;
    }
}

/// Exact scalar inverse NTT (Gentleman-Sande, FIPS 204 Algorithm 42, output scaled by R).
pub fn intt_scalar(a: &mut [i32; N]) {
    let mut k = 256usize;
    let mut len = 1usize;
    while len < N {
        let mut start = 0usize;
        while start < N {
            k -= 1;
            let zeta = -(ZETAS[k] as i64);
            let mut j = start;
            while j < start + len {
                let t = a[j];
                a[j] = t + a[j + len];
                a[j + len] = t - a[j + len];
                a[j + len] = montgomery_reduce(zeta * (a[j + len] as i64));
                j += 1;
            }
            start = j + len;
        }
        len <<= 1;
    }
    let f = INTT_F as i64;
    for coeff in a.iter_mut() {
        *coeff = montgomery_reduce(f * (*coeff as i64));
    }
}

#[cfg(target_arch = "x86_64")]
mod avx2_ntt {
    use super::{INTT_F, N, Q, QINV, ZETAS};
    use core::arch::x86_64::*;

    /// Bit-exact 8-lane Montgomery multiplication matching scalar `montgomery_reduce(x * z)`.
    #[inline(always)]
    unsafe fn mont_mul_8x(x: __m256i, z: __m256i, q_v: __m256i, qinv_v: __m256i) -> __m256i {
        // Even lanes (0, 2, 4, 6)
        let prod_e = _mm256_mul_epi32(x, z);
        let t_e = _mm256_mul_epi32(prod_e, qinv_v);
        let tq_e = _mm256_mul_epi32(t_e, q_v);
        let diff_e = _mm256_sub_epi64(prod_e, tq_e);
        let res_e = _mm256_srli_epi64(diff_e, 32);

        // Odd lanes (1, 3, 5, 7)
        let x_o = _mm256_srli_epi64(x, 32);
        let z_o = _mm256_srli_epi64(z, 32);
        let prod_o = _mm256_mul_epi32(x_o, z_o);
        let t_o = _mm256_mul_epi32(prod_o, qinv_v);
        let tq_o = _mm256_mul_epi32(t_o, q_v);
        let diff_o = _mm256_sub_epi64(prod_o, tq_o);

        // High 32-bit half of diff_o already occupies odd 32-bit lanes (1, 3, 5, 7)
        _mm256_blend_epi32(res_e, diff_o, 0xAA)
    }

    /// AVX2 forward NTT, bit-for-bit identical to `ntt_scalar`.
    #[target_feature(enable = "avx2")]
    pub unsafe fn ntt_avx2(a: &mut [i32; N]) {
        let q_v = _mm256_set1_epi32(Q);
        let qinv_v = _mm256_set1_epi32(QINV);
        let ptr = a.as_mut_ptr();
        let mut k = 0usize;

        // Layers len = 128, 64, 32, 16, 8
        let mut len = 128usize;
        while len >= 8 {
            let mut start = 0usize;
            while start < N {
                k += 1;
                let z_v = _mm256_set1_epi32(ZETAS[k]);
                let mut j = start;
                while j < start + len {
                    let u = _mm256_loadu_si256(ptr.add(j) as *const __m256i);
                    let v = _mm256_loadu_si256(ptr.add(j + len) as *const __m256i);
                    let t = mont_mul_8x(v, z_v, q_v, qinv_v);
                    _mm256_storeu_si256(ptr.add(j) as *mut __m256i, _mm256_add_epi32(u, t));
                    _mm256_storeu_si256(ptr.add(j + len) as *mut __m256i, _mm256_sub_epi32(u, t));
                    j += 8;
                }
                start += 2 * len;
            }
            len >>= 1;
        }

        // Layer len = 4 (process 16 elements per iteration)
        let mut start = 0usize;
        while start < N {
            let z0 = ZETAS[k + 1];
            let z1 = ZETAS[k + 2];
            k += 2;
            let z_v = _mm256_set_epi32(z1, z1, z1, z1, z0, z0, z0, z0);

            let b0 = _mm256_loadu_si256(ptr.add(start) as *const __m256i);
            let b1 = _mm256_loadu_si256(ptr.add(start + 8) as *const __m256i);
            let u = _mm256_permute2x128_si256(b0, b1, 0x20);
            let v = _mm256_permute2x128_si256(b0, b1, 0x31);
            let t = mont_mul_8x(v, z_v, q_v, qinv_v);
            let u_new = _mm256_add_epi32(u, t);
            let v_new = _mm256_sub_epi32(u, t);
            let r0 = _mm256_permute2x128_si256(u_new, v_new, 0x20);
            let r1 = _mm256_permute2x128_si256(u_new, v_new, 0x31);
            _mm256_storeu_si256(ptr.add(start) as *mut __m256i, r0);
            _mm256_storeu_si256(ptr.add(start + 8) as *mut __m256i, r1);
            start += 16;
        }

        // Layer len = 2 (process 16 elements per iteration)
        let mut start = 0usize;
        while start < N {
            let z0 = ZETAS[k + 1];
            let z1 = ZETAS[k + 2];
            let z2 = ZETAS[k + 3];
            let z3 = ZETAS[k + 4];
            k += 4;
            let z_v = _mm256_set_epi32(z3, z3, z1, z1, z2, z2, z0, z0);

            let b0 = _mm256_loadu_si256(ptr.add(start) as *const __m256i);
            let b1 = _mm256_loadu_si256(ptr.add(start + 8) as *const __m256i);
            let u = _mm256_unpacklo_epi64(b0, b1);
            let v = _mm256_unpackhi_epi64(b0, b1);
            let t = mont_mul_8x(v, z_v, q_v, qinv_v);
            let u_new = _mm256_add_epi32(u, t);
            let v_new = _mm256_sub_epi32(u, t);
            let r0 = _mm256_unpacklo_epi64(u_new, v_new);
            let r1 = _mm256_unpackhi_epi64(u_new, v_new);
            _mm256_storeu_si256(ptr.add(start) as *mut __m256i, r0);
            _mm256_storeu_si256(ptr.add(start + 8) as *mut __m256i, r1);
            start += 16;
        }

        // Layer len = 1 (process 16 elements per iteration)
        let mut start = 0usize;
        while start < N {
            let z0 = ZETAS[k + 1];
            let z1 = ZETAS[k + 2];
            let z2 = ZETAS[k + 3];
            let z3 = ZETAS[k + 4];
            let z4 = ZETAS[k + 5];
            let z5 = ZETAS[k + 6];
            let z6 = ZETAS[k + 7];
            let z7 = ZETAS[k + 8];
            k += 8;
            let z_v = _mm256_set_epi32(z7, z3, z6, z2, z5, z1, z4, z0);

            let b0 = _mm256_loadu_si256(ptr.add(start) as *const __m256i);
            let b1 = _mm256_loadu_si256(ptr.add(start + 8) as *const __m256i);
            let t0 = _mm256_unpacklo_epi32(b0, b1);
            let t1 = _mm256_unpackhi_epi32(b0, b1);
            let u = _mm256_unpacklo_epi64(t0, t1);
            let v = _mm256_unpackhi_epi64(t0, t1);
            let t = mont_mul_8x(v, z_v, q_v, qinv_v);
            let u_new = _mm256_add_epi32(u, t);
            let v_new = _mm256_sub_epi32(u, t);
            let r0 = _mm256_unpacklo_epi32(u_new, v_new);
            let r1 = _mm256_unpackhi_epi32(u_new, v_new);
            let out0 = _mm256_unpacklo_epi64(r0, r1);
            let out1 = _mm256_unpackhi_epi64(r0, r1);
            _mm256_storeu_si256(ptr.add(start) as *mut __m256i, out0);
            _mm256_storeu_si256(ptr.add(start + 8) as *mut __m256i, out1);
            start += 16;
        }
    }

    /// AVX2 inverse NTT, bit-for-bit identical to `intt_scalar`.
    #[target_feature(enable = "avx2")]
    pub unsafe fn intt_avx2(a: &mut [i32; N]) {
        let q_v = _mm256_set1_epi32(Q);
        let qinv_v = _mm256_set1_epi32(QINV);
        let ptr = a.as_mut_ptr();
        let mut k = 256usize;

        // Layer len = 1
        let mut start = 0usize;
        while start < N {
            let z0 = -ZETAS[k - 1];
            let z1 = -ZETAS[k - 2];
            let z2 = -ZETAS[k - 3];
            let z3 = -ZETAS[k - 4];
            let z4 = -ZETAS[k - 5];
            let z5 = -ZETAS[k - 6];
            let z6 = -ZETAS[k - 7];
            let z7 = -ZETAS[k - 8];
            k -= 8;
            let z_v = _mm256_set_epi32(z7, z3, z6, z2, z5, z1, z4, z0);

            let b0 = _mm256_loadu_si256(ptr.add(start) as *const __m256i);
            let b1 = _mm256_loadu_si256(ptr.add(start + 8) as *const __m256i);
            let t0 = _mm256_unpacklo_epi32(b0, b1);
            let t1 = _mm256_unpackhi_epi32(b0, b1);
            let u = _mm256_unpacklo_epi64(t0, t1);
            let v = _mm256_unpackhi_epi64(t0, t1);
            let u_new = _mm256_add_epi32(u, v);
            let v_new = mont_mul_8x(_mm256_sub_epi32(u, v), z_v, q_v, qinv_v);
            let r0 = _mm256_unpacklo_epi32(u_new, v_new);
            let r1 = _mm256_unpackhi_epi32(u_new, v_new);
            let out0 = _mm256_unpacklo_epi64(r0, r1);
            let out1 = _mm256_unpackhi_epi64(r0, r1);
            _mm256_storeu_si256(ptr.add(start) as *mut __m256i, out0);
            _mm256_storeu_si256(ptr.add(start + 8) as *mut __m256i, out1);
            start += 16;
        }

        // Layer len = 2
        let mut start = 0usize;
        while start < N {
            let z0 = -ZETAS[k - 1];
            let z1 = -ZETAS[k - 2];
            let z2 = -ZETAS[k - 3];
            let z3 = -ZETAS[k - 4];
            k -= 4;
            let z_v = _mm256_set_epi32(z3, z3, z1, z1, z2, z2, z0, z0);

            let b0 = _mm256_loadu_si256(ptr.add(start) as *const __m256i);
            let b1 = _mm256_loadu_si256(ptr.add(start + 8) as *const __m256i);
            let u = _mm256_unpacklo_epi64(b0, b1);
            let v = _mm256_unpackhi_epi64(b0, b1);
            let u_new = _mm256_add_epi32(u, v);
            let v_new = mont_mul_8x(_mm256_sub_epi32(u, v), z_v, q_v, qinv_v);
            let r0 = _mm256_unpacklo_epi64(u_new, v_new);
            let r1 = _mm256_unpackhi_epi64(u_new, v_new);
            _mm256_storeu_si256(ptr.add(start) as *mut __m256i, r0);
            _mm256_storeu_si256(ptr.add(start + 8) as *mut __m256i, r1);
            start += 16;
        }

        // Layer len = 4
        let mut start = 0usize;
        while start < N {
            let z0 = -ZETAS[k - 1];
            let z1 = -ZETAS[k - 2];
            k -= 2;
            let z_v = _mm256_set_epi32(z1, z1, z1, z1, z0, z0, z0, z0);

            let b0 = _mm256_loadu_si256(ptr.add(start) as *const __m256i);
            let b1 = _mm256_loadu_si256(ptr.add(start + 8) as *const __m256i);
            let u = _mm256_permute2x128_si256(b0, b1, 0x20);
            let v = _mm256_permute2x128_si256(b0, b1, 0x31);
            let u_new = _mm256_add_epi32(u, v);
            let v_new = mont_mul_8x(_mm256_sub_epi32(u, v), z_v, q_v, qinv_v);
            let r0 = _mm256_permute2x128_si256(u_new, v_new, 0x20);
            let r1 = _mm256_permute2x128_si256(u_new, v_new, 0x31);
            _mm256_storeu_si256(ptr.add(start) as *mut __m256i, r0);
            _mm256_storeu_si256(ptr.add(start + 8) as *mut __m256i, r1);
            start += 16;
        }

        // Layers len = 8, 16, 32, 64, 128
        let mut len = 8usize;
        while len < N {
            let mut start = 0usize;
            while start < N {
                k -= 1;
                let z_v = _mm256_set1_epi32(-ZETAS[k]);
                let mut j = start;
                while j < start + len {
                    let u = _mm256_loadu_si256(ptr.add(j) as *const __m256i);
                    let v = _mm256_loadu_si256(ptr.add(j + len) as *const __m256i);
                    let u_new = _mm256_add_epi32(u, v);
                    let v_new = mont_mul_8x(_mm256_sub_epi32(u, v), z_v, q_v, qinv_v);
                    _mm256_storeu_si256(ptr.add(j) as *mut __m256i, u_new);
                    _mm256_storeu_si256(ptr.add(j + len) as *mut __m256i, v_new);
                    j += 8;
                }
                start += 2 * len;
            }
            len <<= 1;
        }

        // Final scaling by INTT_F
        let f_v = _mm256_set1_epi32(INTT_F);
        let mut j = 0usize;
        while j < N {
            let x = _mm256_loadu_si256(ptr.add(j) as *const __m256i);
            let y = mont_mul_8x(x, f_v, q_v, qinv_v);
            _mm256_storeu_si256(ptr.add(j) as *mut __m256i, y);
            j += 8;
        }
    }

    /// AVX2 pointwise Montgomery multiplication of two 256-coeff polynomials.
    #[target_feature(enable = "avx2")]
    pub unsafe fn poly_pointwise_avx2(c: &mut [i32; N], a: &[i32; N], b: &[i32; N]) {
        let q_v = _mm256_set1_epi32(Q);
        let qinv_v = _mm256_set1_epi32(QINV);
        let pa = a.as_ptr();
        let pb = b.as_ptr();
        let pc = c.as_mut_ptr();
        let mut j = 0usize;
        while j < N {
            let va = _mm256_loadu_si256(pa.add(j) as *const __m256i);
            let vb = _mm256_loadu_si256(pb.add(j) as *const __m256i);
            let vc = mont_mul_8x(va, vb, q_v, qinv_v);
            _mm256_storeu_si256(pc.add(j) as *mut __m256i, vc);
            j += 8;
        }
    }
}

/// Calls AVX2 NTT when supported on x86_64, falling back to scalar otherwise.
#[inline]
pub fn ntt(a: &mut [i32; N]) {
    #[cfg(target_arch = "x86_64")]
    {
        if is_x86_feature_detected!("avx2") {
            unsafe { avx2_ntt::ntt_avx2(a) };
            return;
        }
    }
    ntt_scalar(a);
}

/// Calls AVX2 INTT when supported on x86_64, falling back to scalar otherwise.
#[inline]
pub fn intt(a: &mut [i32; N]) {
    #[cfg(target_arch = "x86_64")]
    {
        if is_x86_feature_detected!("avx2") {
            unsafe { avx2_ntt::intt_avx2(a) };
            return;
        }
    }
    intt_scalar(a);
}

/// Direct access to the AVX2 forward NTT on x86_64 CPUs with AVX2 support.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
pub unsafe fn ntt_avx2(a: &mut [i32; N]) {
    avx2_ntt::ntt_avx2(a);
}

/// Direct access to the AVX2 inverse NTT on x86_64 CPUs with AVX2 support.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
pub unsafe fn intt_avx2(a: &mut [i32; N]) {
    avx2_ntt::intt_avx2(a);
}

#[inline]
fn poly_pointwise(c: &mut [i32; N], a: &[i32; N], b: &[i32; N]) {
    #[cfg(target_arch = "x86_64")]
    {
        if is_x86_feature_detected!("avx2") {
            unsafe { avx2_ntt::poly_pointwise_avx2(c, a, b) };
            return;
        }
    }
    for i in 0..N {
        c[i] = montgomery_reduce((a[i] as i64) * (b[i] as i64));
    }
}

#[inline]
fn poly_add(c: &mut [i32; N], a: &[i32; N], b: &[i32; N]) {
    for i in 0..N {
        c[i] = a[i] + b[i];
    }
}

#[inline]
fn poly_sub(c: &mut [i32; N], a: &[i32; N], b: &[i32; N]) {
    for i in 0..N {
        c[i] = a[i] - b[i];
    }
}

#[inline]
fn poly_reduce(a: &mut [i32; N]) {
    for c in a.iter_mut() {
        *c = reduce32(*c);
    }
}

#[inline]
fn poly_caddq(a: &mut [i32; N]) {
    for c in a.iter_mut() {
        *c = caddq(*c);
    }
}

#[inline]
fn poly_shiftl(a: &mut [i32; N]) {
    for c in a.iter_mut() {
        *c <<= D;
    }
}

/// Power2Round (FIPS 204 Algorithm 35): decomposes `a` in `[0, Q-1]` into `(a1, a0)`
/// such that `a = a1 * 2^D + a0` with `-2^(D-1) < a0 <= 2^(D-1)`.
#[inline(always)]
fn power2round(a: i32) -> (i32, i32) {
    let a1 = (a + (1 << (D - 1)) - 1) >> D;
    let a0 = a - (a1 << D);
    (a1, a0)
}

/// Decompose (FIPS 204 Algorithm 36) for `gamma2 = (Q - 1) / 32 = 261,888`.
/// Returns `(a1, a0)` with `a1 in [0, 15]` and `|a0| <= gamma2`.
#[inline(always)]
fn decompose(a: i32) -> (i32, i32) {
    let mut a1 = (a + 127) >> 7;
    a1 = (a1 * 1025 + (1 << 21)) >> 22;
    a1 &= 15;
    let mut a0 = a - a1 * 2 * GAMMA2;
    a0 -= (((Q - 1) / 2 - a0) >> 31) & Q;
    (a1, a0)
}

/// MakeHint (FIPS 204 Algorithm 39).
#[inline(always)]
fn make_hint(a0: i32, a1: i32) -> u8 {
    if a0 > GAMMA2 || a0 < -GAMMA2 || (a0 == -GAMMA2 && a1 != 0) {
        1
    } else {
        0
    }
}

/// UseHint (FIPS 204 Algorithm 40) for `gamma2 = (Q - 1) / 32`.
#[inline(always)]
fn use_hint(a: i32, hint: u8) -> i32 {
    let (a1, a0) = decompose(a);
    if hint == 0 {
        return a1;
    }
    if a0 > 0 {
        (a1 + 1) & 15
    } else {
        (a1 - 1) & 15
    }
}

/// Returns `true` if any coefficient has `|c| >= bound`.
fn poly_chknorm(a: &[i32; N], bound: i32) -> bool {
    if bound > (Q - 1) / 8 {
        return true;
    }
    for &c in a.iter() {
        let mut t = c >> 31;
        t = c - (t & (2 * c)); // |c|
        if t >= bound {
            return true;
        }
    }
    false
}

/// Samples a uniform polynomial in `[0, Q-1]` via SHAKE128 (RejNTTPoly, FIPS 204 Algorithm 30).
fn poly_uniform(rho: &[u8; SEED_BYTES], nonce: u16) -> [i32; N] {
    let mut xof = Shake128::new();
    xof.absorb(rho);
    xof.absorb(&nonce.to_le_bytes());
    xof.finalize();

    let mut out = [0i32; N];
    let mut ctr = 0usize;
    let mut buf = [0u8; Shake128::RATE];
    while ctr < N {
        xof.squeeze(&mut buf);
        let mut pos = 0usize;
        while pos + 3 <= buf.len() && ctr < N {
            let t = (buf[pos] as u32)
                | ((buf[pos + 1] as u32) << 8)
                | (((buf[pos + 2] as u32) & 0x7F) << 16);
            pos += 3;
            if (t as i32) < Q {
                out[ctr] = t as i32;
                ctr += 1;
            }
        }
    }
    out
}

/// Samples a secret polynomial with coefficients in `[-ETA, ETA]` (`ETA = 4`) via SHAKE256.
fn poly_uniform_eta(seed: &[u8; CRH_BYTES], nonce: u16) -> [i32; N] {
    let mut xof = Shake256::new();
    xof.absorb(seed);
    xof.absorb(&nonce.to_le_bytes());
    xof.finalize();

    let mut out = [0i32; N];
    let mut ctr = 0usize;
    let mut buf = [0u8; Shake256::RATE];
    while ctr < N {
        xof.squeeze(&mut buf);
        for &b in &buf {
            let t0 = (b & 0x0F) as i32;
            let t1 = (b >> 4) as i32;
            if t0 < 9 && ctr < N {
                out[ctr] = ETA - t0;
                ctr += 1;
            }
            if t1 < 9 && ctr < N {
                out[ctr] = ETA - t1;
                ctr += 1;
            }
            if ctr == N {
                break;
            }
        }
    }
    out
}

/// Samples masking polynomial `y` in `[-(GAMMA1-1), GAMMA1]` via SHAKE256 (`GAMMA1 = 2^19`).
fn poly_uniform_gamma1(seed: &[u8; CRH_BYTES], nonce: u16) -> [i32; N] {
    let mut xof = Shake256::new();
    xof.absorb(seed);
    xof.absorb(&nonce.to_le_bytes());
    xof.finalize();

    let mut buf = [0u8; POLYZ_PACKED_BYTES];
    xof.squeeze(&mut buf);
    polyz_unpack(&buf)
}

/// Samples challenge polynomial `c` with `TAU = 49` entries in `{-1, 1}` (FIPS 204 Algorithm 29).
fn poly_challenge(c_tilde: &[u8; CTILDE_BYTES]) -> [i32; N] {
    let mut xof = Shake256::new();
    xof.absorb(c_tilde);
    xof.finalize();

    let mut buf = [0u8; Shake256::RATE];
    xof.squeeze(&mut buf);

    let mut signs = u64::from_le_bytes([
        buf[0], buf[1], buf[2], buf[3], buf[4], buf[5], buf[6], buf[7],
    ]);
    let mut pos = 8usize;

    let mut c = [0i32; N];
    for i in (N - TAU)..N {
        let b = loop {
            if pos >= buf.len() {
                xof.squeeze(&mut buf);
                pos = 0;
            }
            let cand = buf[pos] as usize;
            pos += 1;
            if cand <= i {
                break cand;
            }
        };
        c[i] = c[b];
        c[b] = 1 - 2 * ((signs & 1) as i32);
        signs >>= 1;
    }
    c
}

// ---------- Bit-packing / unpacking (exact FIPS 204 wire format) ----------

fn polyt1_pack(out: &mut [u8], a: &[i32; N]) {
    for i in 0..(N / 4) {
        let a0 = a[4 * i] as u32;
        let a1 = a[4 * i + 1] as u32;
        let a2 = a[4 * i + 2] as u32;
        let a3 = a[4 * i + 3] as u32;
        out[5 * i] = (a0 & 0xFF) as u8;
        out[5 * i + 1] = ((a0 >> 8) | (a1 << 2)) as u8;
        out[5 * i + 2] = ((a1 >> 6) | (a2 << 4)) as u8;
        out[5 * i + 3] = ((a2 >> 4) | (a3 << 6)) as u8;
        out[5 * i + 4] = (a3 >> 2) as u8;
    }
}

fn polyt1_unpack(inp: &[u8]) -> [i32; N] {
    let mut r = [0i32; N];
    for i in 0..(N / 4) {
        r[4 * i] = (((inp[5 * i] as u32) | ((inp[5 * i + 1] as u32) << 8)) & 0x3FF) as i32;
        r[4 * i + 1] =
            ((((inp[5 * i + 1] as u32) >> 2) | ((inp[5 * i + 2] as u32) << 6)) & 0x3FF) as i32;
        r[4 * i + 2] =
            ((((inp[5 * i + 2] as u32) >> 4) | ((inp[5 * i + 3] as u32) << 4)) & 0x3FF) as i32;
        r[4 * i + 3] =
            ((((inp[5 * i + 3] as u32) >> 6) | ((inp[5 * i + 4] as u32) << 2)) & 0x3FF) as i32;
    }
    r
}

fn polyt0_pack(out: &mut [u8], a: &[i32; N]) {
    let half = 1i32 << (D - 1);
    for i in 0..(N / 8) {
        let mut t = [0u32; 8];
        for j in 0..8 {
            t[j] = (half - a[8 * i + j]) as u32;
        }
        out[13 * i] = t[0] as u8;
        out[13 * i + 1] = ((t[0] >> 8) | (t[1] << 5)) as u8;
        out[13 * i + 2] = (t[1] >> 3) as u8;
        out[13 * i + 3] = ((t[1] >> 11) | (t[2] << 2)) as u8;
        out[13 * i + 4] = ((t[2] >> 6) | (t[3] << 7)) as u8;
        out[13 * i + 5] = (t[3] >> 1) as u8;
        out[13 * i + 6] = ((t[3] >> 9) | (t[4] << 4)) as u8;
        out[13 * i + 7] = (t[4] >> 4) as u8;
        out[13 * i + 8] = ((t[4] >> 12) | (t[5] << 1)) as u8;
        out[13 * i + 9] = ((t[5] >> 7) | (t[6] << 6)) as u8;
        out[13 * i + 10] = (t[6] >> 2) as u8;
        out[13 * i + 11] = ((t[6] >> 10) | (t[7] << 3)) as u8;
        out[13 * i + 12] = (t[7] >> 5) as u8;
    }
}

fn polyt0_unpack(inp: &[u8]) -> [i32; N] {
    let half = 1i32 << (D - 1);
    let mut r = [0i32; N];
    for i in 0..(N / 8) {
        let b = &inp[13 * i..13 * i + 13];
        r[8 * i] = (((b[0] as u32) | ((b[1] as u32) << 8)) & 0x1FFF) as i32;
        r[8 * i + 1] =
            ((((b[1] as u32) >> 5) | ((b[2] as u32) << 3) | ((b[3] as u32) << 11)) & 0x1FFF) as i32;
        r[8 * i + 2] = ((((b[3] as u32) >> 2) | ((b[4] as u32) << 6)) & 0x1FFF) as i32;
        r[8 * i + 3] =
            ((((b[4] as u32) >> 7) | ((b[5] as u32) << 1) | ((b[6] as u32) << 9)) & 0x1FFF) as i32;
        r[8 * i + 4] =
            ((((b[6] as u32) >> 4) | ((b[7] as u32) << 4) | ((b[8] as u32) << 12)) & 0x1FFF) as i32;
        r[8 * i + 5] = ((((b[8] as u32) >> 1) | ((b[9] as u32) << 7)) & 0x1FFF) as i32;
        r[8 * i + 6] =
            ((((b[9] as u32) >> 6) | ((b[10] as u32) << 2) | ((b[11] as u32) << 10)) & 0x1FFF)
                as i32;
        r[8 * i + 7] = ((((b[11] as u32) >> 3) | ((b[12] as u32) << 5)) & 0x1FFF) as i32;
        for j in 0..8 {
            r[8 * i + j] = half - r[8 * i + j];
        }
    }
    r
}

fn polyeta_pack(out: &mut [u8], a: &[i32; N]) {
    for i in 0..(N / 2) {
        let t0 = (ETA - a[2 * i]) as u8;
        let t1 = (ETA - a[2 * i + 1]) as u8;
        out[i] = t0 | (t1 << 4);
    }
}

fn polyeta_unpack(inp: &[u8]) -> [i32; N] {
    let mut r = [0i32; N];
    for i in 0..(N / 2) {
        r[2 * i] = ETA - ((inp[i] & 0x0F) as i32);
        r[2 * i + 1] = ETA - ((inp[i] >> 4) as i32);
    }
    r
}

fn polyz_pack(out: &mut [u8], a: &[i32; N]) {
    for i in 0..(N / 2) {
        let t0 = (GAMMA1 - a[2 * i]) as u32;
        let t1 = (GAMMA1 - a[2 * i + 1]) as u32;
        out[5 * i] = t0 as u8;
        out[5 * i + 1] = (t0 >> 8) as u8;
        out[5 * i + 2] = ((t0 >> 16) | (t1 << 4)) as u8;
        out[5 * i + 3] = (t1 >> 4) as u8;
        out[5 * i + 4] = (t1 >> 12) as u8;
    }
}

fn polyz_unpack(inp: &[u8]) -> [i32; N] {
    let mut r = [0i32; N];
    for i in 0..(N / 2) {
        let t0 = (inp[5 * i] as u32)
            | ((inp[5 * i + 1] as u32) << 8)
            | (((inp[5 * i + 2] as u32) & 0x0F) << 16);
        let t1 = ((inp[5 * i + 2] as u32) >> 4)
            | ((inp[5 * i + 3] as u32) << 4)
            | ((inp[5 * i + 4] as u32) << 12);
        r[2 * i] = GAMMA1 - (t0 as i32);
        r[2 * i + 1] = GAMMA1 - (t1 as i32);
    }
    r
}

fn polyw1_pack(out: &mut [u8], a: &[i32; N]) {
    for i in 0..(N / 2) {
        out[i] = (a[2 * i] as u8) | ((a[2 * i + 1] as u8) << 4);
    }
}

fn pack_pk(rho: &[u8; SEED_BYTES], t1: &[[i32; N]; K]) -> [u8; PK_BYTES] {
    let mut pk = [0u8; PK_BYTES];
    pk[..SEED_BYTES].copy_from_slice(rho);
    for i in 0..K {
        let off = SEED_BYTES + i * POLYT1_PACKED_BYTES;
        polyt1_pack(&mut pk[off..off + POLYT1_PACKED_BYTES], &t1[i]);
    }
    pk
}

fn unpack_pk(pk: &[u8; PK_BYTES]) -> ([u8; SEED_BYTES], [[i32; N]; K]) {
    let mut rho = [0u8; SEED_BYTES];
    rho.copy_from_slice(&pk[..SEED_BYTES]);
    let mut t1 = [[0i32; N]; K];
    for i in 0..K {
        let off = SEED_BYTES + i * POLYT1_PACKED_BYTES;
        t1[i] = polyt1_unpack(&pk[off..off + POLYT1_PACKED_BYTES]);
    }
    (rho, t1)
}

fn pack_sk(
    rho: &[u8; SEED_BYTES],
    key: &[u8; SEED_BYTES],
    tr: &[u8; TR_BYTES],
    s1: &[[i32; N]; L],
    s2: &[[i32; N]; K],
    t0: &[[i32; N]; K],
) -> [u8; SK_BYTES] {
    let mut sk = [0u8; SK_BYTES];
    let mut pos = 0usize;
    sk[pos..pos + SEED_BYTES].copy_from_slice(rho);
    pos += SEED_BYTES;
    sk[pos..pos + SEED_BYTES].copy_from_slice(key);
    pos += SEED_BYTES;
    sk[pos..pos + TR_BYTES].copy_from_slice(tr);
    pos += TR_BYTES;
    for i in 0..L {
        polyeta_pack(&mut sk[pos..pos + POLYETA_PACKED_BYTES], &s1[i]);
        pos += POLYETA_PACKED_BYTES;
    }
    for i in 0..K {
        polyeta_pack(&mut sk[pos..pos + POLYETA_PACKED_BYTES], &s2[i]);
        pos += POLYETA_PACKED_BYTES;
    }
    for i in 0..K {
        polyt0_pack(&mut sk[pos..pos + POLYT0_PACKED_BYTES], &t0[i]);
        pos += POLYT0_PACKED_BYTES;
    }
    sk
}

struct UnpackedSk {
    rho: [u8; SEED_BYTES],
    key: [u8; SEED_BYTES],
    tr: [u8; TR_BYTES],
    s1: [[i32; N]; L],
    s2: [[i32; N]; K],
    t0: [[i32; N]; K],
}

fn unpack_sk(sk: &[u8; SK_BYTES]) -> UnpackedSk {
    let mut pos = 0usize;
    let mut rho = [0u8; SEED_BYTES];
    rho.copy_from_slice(&sk[pos..pos + SEED_BYTES]);
    pos += SEED_BYTES;
    let mut key = [0u8; SEED_BYTES];
    key.copy_from_slice(&sk[pos..pos + SEED_BYTES]);
    pos += SEED_BYTES;
    let mut tr = [0u8; TR_BYTES];
    tr.copy_from_slice(&sk[pos..pos + TR_BYTES]);
    pos += TR_BYTES;
    let mut s1 = [[0i32; N]; L];
    for item in s1.iter_mut() {
        *item = polyeta_unpack(&sk[pos..pos + POLYETA_PACKED_BYTES]);
        pos += POLYETA_PACKED_BYTES;
    }
    let mut s2 = [[0i32; N]; K];
    for item in s2.iter_mut() {
        *item = polyeta_unpack(&sk[pos..pos + POLYETA_PACKED_BYTES]);
        pos += POLYETA_PACKED_BYTES;
    }
    let mut t0 = [[0i32; N]; K];
    for item in t0.iter_mut() {
        *item = polyt0_unpack(&sk[pos..pos + POLYT0_PACKED_BYTES]);
        pos += POLYT0_PACKED_BYTES;
    }
    UnpackedSk {
        rho,
        key,
        tr,
        s1,
        s2,
        t0,
    }
}

fn pack_sig(c_tilde: &[u8; CTILDE_BYTES], z: &[[i32; N]; L], h: &[[u8; N]; K]) -> [u8; SIG_BYTES] {
    let mut sig = [0u8; SIG_BYTES];
    let mut pos = 0usize;
    sig[pos..pos + CTILDE_BYTES].copy_from_slice(c_tilde);
    pos += CTILDE_BYTES;
    for i in 0..L {
        polyz_pack(&mut sig[pos..pos + POLYZ_PACKED_BYTES], &z[i]);
        pos += POLYZ_PACKED_BYTES;
    }
    let hint_base = pos;
    let mut k_idx = 0usize;
    for i in 0..K {
        for j in 0..N {
            if h[i][j] != 0 {
                sig[hint_base + k_idx] = j as u8;
                k_idx += 1;
            }
        }
        sig[hint_base + OMEGA + i] = k_idx as u8;
    }
    sig
}

fn unpack_sig(sig: &[u8; SIG_BYTES]) -> Option<([u8; CTILDE_BYTES], [[i32; N]; L], [[u8; N]; K])> {
    let mut pos = 0usize;
    let mut c_tilde = [0u8; CTILDE_BYTES];
    c_tilde.copy_from_slice(&sig[pos..pos + CTILDE_BYTES]);
    pos += CTILDE_BYTES;
    let mut z = [[0i32; N]; L];
    for item in z.iter_mut() {
        *item = polyz_unpack(&sig[pos..pos + POLYZ_PACKED_BYTES]);
        pos += POLYZ_PACKED_BYTES;
    }
    let hint_bytes = &sig[pos..pos + POLYVECH_PACKED_BYTES];
    let mut h = [[0u8; N]; K];
    let mut k_idx = 0usize;
    for i in 0..K {
        let limit = hint_bytes[OMEGA + i] as usize;
        if limit < k_idx || limit > OMEGA {
            return None;
        }
        let mut prev = 0usize;
        for j in k_idx..limit {
            let idx = hint_bytes[j] as usize;
            if j > k_idx && idx <= prev {
                return None;
            }
            h[i][idx] = 1;
            prev = idx;
        }
        k_idx = limit;
    }
    for &b in &hint_bytes[k_idx..OMEGA] {
        if b != 0 {
            return None;
        }
    }
    Some((c_tilde, z, h))
}

fn expand_mat(rho: &[u8; SEED_BYTES]) -> [[[i32; N]; L]; K] {
    let mut mat = [[[0i32; N]; L]; K];
    for i in 0..K {
        for j in 0..L {
            let nonce = ((i as u16) << 8) | (j as u16);
            mat[i][j] = poly_uniform(rho, nonce);
        }
    }
    mat
}

fn compute_mu(tr: &[u8; TR_BYTES], msg: &[u8], ctx: &[u8]) -> [u8; CRH_BYTES] {
    let mut xof = Shake256::new();
    xof.absorb(tr);
    xof.absorb(&[0u8, ctx.len() as u8]);
    xof.absorb(ctx);
    xof.absorb(msg);
    xof.finalize();
    let mut mu = [0u8; CRH_BYTES];
    xof.squeeze(&mut mu);
    mu
}

/// FIPS 204 ML-DSA-65 KeyGen from a 32-byte seed `xi`.
/// Returns `(public_key, secret_key)`.
pub fn keygen(xi: &[u8; SEED_BYTES]) -> ([u8; PK_BYTES], [u8; SK_BYTES]) {
    let mut xof = Shake256::new();
    xof.absorb(xi);
    xof.absorb(&[K as u8, L as u8]);
    xof.finalize();

    let mut seedbuf = [0u8; 2 * SEED_BYTES + CRH_BYTES];
    xof.squeeze(&mut seedbuf);

    let mut rho = [0u8; SEED_BYTES];
    let mut rhoprime = [0u8; CRH_BYTES];
    let mut key = [0u8; SEED_BYTES];
    rho.copy_from_slice(&seedbuf[0..32]);
    rhoprime.copy_from_slice(&seedbuf[32..96]);
    key.copy_from_slice(&seedbuf[96..128]);

    let mat = expand_mat(&rho);

    let mut s1 = [[0i32; N]; L];
    for (i, poly) in s1.iter_mut().enumerate() {
        *poly = poly_uniform_eta(&rhoprime, i as u16);
    }
    let mut s2 = [[0i32; N]; K];
    for (i, poly) in s2.iter_mut().enumerate() {
        *poly = poly_uniform_eta(&rhoprime, (L + i) as u16);
    }

    let mut s1_hat = s1;
    for poly in s1_hat.iter_mut() {
        ntt(poly);
    }

    let mut t1 = [[0i32; N]; K];
    let mut t0 = [[0i32; N]; K];
    for i in 0..K {
        let mut acc = [0i32; N];
        let mut prod = [0i32; N];
        for j in 0..L {
            poly_pointwise(&mut prod, &mat[i][j], &s1_hat[j]);
            for idx in 0..N {
                acc[idx] += prod[idx];
            }
        }
        poly_reduce(&mut acc);
        intt(&mut acc);
        for idx in 0..N {
            let v = freeze(acc[idx] + s2[i][idx]);
            let (hi, lo) = power2round(v);
            t1[i][idx] = hi;
            t0[i][idx] = lo;
        }
    }

    let pk = pack_pk(&rho, &t1);
    let mut tr = [0u8; TR_BYTES];
    crate::keccak::shake256(&pk, &mut tr);
    let sk = pack_sk(&rho, &key, &tr, &s1, &s2, &t0);
    (pk, sk)
}

/// FIPS 204 ML-DSA-65 Signing (Pure ML-DSA with context `ctx`, empty `&[]` by default).
/// Uses deterministic signing when `rnd == [0u8; 32]`.
pub fn sign_with_ctx(
    sk_bytes: &[u8; SK_BYTES],
    msg: &[u8],
    ctx: &[u8],
    rnd: &[u8; RNDBYTES],
) -> [u8; SIG_BYTES] {
    assert!(ctx.len() <= 255, "FIPS 204 context length must be <= 255");
    let sk = unpack_sk(sk_bytes);
    let mu = compute_mu(&sk.tr, msg, ctx);
    sign_internal_mu_unpacked(&sk, &mu, rnd)
}

/// FIPS 204 ML-DSA-65 Internal Signing directly over precomputed 64-byte message representative `mu`.
pub fn sign_internal_mu(
    sk_bytes: &[u8; SK_BYTES],
    mu: &[u8; CRH_BYTES],
    rnd: &[u8; RNDBYTES],
) -> [u8; SIG_BYTES] {
    let sk = unpack_sk(sk_bytes);
    sign_internal_mu_unpacked(&sk, mu, rnd)
}

fn sign_internal_mu_unpacked(
    sk: &UnpackedSk,
    mu: &[u8; CRH_BYTES],
    rnd: &[u8; RNDBYTES],
) -> [u8; SIG_BYTES] {
    let mu = *mu;

    let mut rhoprime = [0u8; CRH_BYTES];
    {
        let mut xof = Shake256::new();
        xof.absorb(&sk.key);
        xof.absorb(rnd);
        xof.absorb(&mu);
        xof.finalize();
        xof.squeeze(&mut rhoprime);
    }

    let mat = expand_mat(&sk.rho);
    let mut s1_hat = sk.s1;
    for p in s1_hat.iter_mut() {
        ntt(p);
    }
    let mut s2_hat = sk.s2;
    for p in s2_hat.iter_mut() {
        ntt(p);
    }
    let mut t0_hat = sk.t0;
    for p in t0_hat.iter_mut() {
        ntt(p);
    }

    let mut kappa: u16 = 0;
    loop {
        let mut y = [[0i32; N]; L];
        for (i, poly) in y.iter_mut().enumerate() {
            *poly = poly_uniform_gamma1(&rhoprime, kappa + (i as u16));
        }
        kappa = kappa.wrapping_add(L as u16);

        let mut z = y;
        for p in z.iter_mut() {
            ntt(p);
        }

        let mut w1 = [[0i32; N]; K];
        let mut w0 = [[0i32; N]; K];
        let mut w1_packed = [0u8; K * POLYW1_PACKED_BYTES];

        for i in 0..K {
            let mut acc = [0i32; N];
            let mut prod = [0i32; N];
            for j in 0..L {
                poly_pointwise(&mut prod, &mat[i][j], &z[j]);
                for idx in 0..N {
                    acc[idx] += prod[idx];
                }
            }
            poly_reduce(&mut acc);
            intt(&mut acc);
            poly_caddq(&mut acc);
            for idx in 0..N {
                let (hi, lo) = decompose(acc[idx]);
                w1[i][idx] = hi;
                w0[i][idx] = lo;
            }
            polyw1_pack(
                &mut w1_packed[i * POLYW1_PACKED_BYTES..(i + 1) * POLYW1_PACKED_BYTES],
                &w1[i],
            );
        }

        let mut c_tilde = [0u8; CTILDE_BYTES];
        {
            let mut xof = Shake256::new();
            xof.absorb(&mu);
            xof.absorb(&w1_packed);
            xof.finalize();
            xof.squeeze(&mut c_tilde);
        }

        let mut cp = poly_challenge(&c_tilde);
        ntt(&mut cp);

        // Compute z = y + c * s1
        let mut z_reject = false;
        let mut z_out = [[0i32; N]; L];
        for i in 0..L {
            let mut cs1 = [0i32; N];
            poly_pointwise(&mut cs1, &cp, &s1_hat[i]);
            intt(&mut cs1);
            poly_add(&mut z_out[i], &cs1, &y[i]);
            poly_reduce(&mut z_out[i]);
            if poly_chknorm(&z_out[i], GAMMA1 - BETA) {
                z_reject = true;
                break;
            }
        }
        if z_reject {
            continue;
        }

        // Check r0 = LowBits(w - c * s2)
        let mut r0_reject = false;
        let mut w0_minus_cs2 = [[0i32; N]; K];
        for i in 0..K {
            let mut cs2 = [0i32; N];
            poly_pointwise(&mut cs2, &cp, &s2_hat[i]);
            intt(&mut cs2);
            poly_sub(&mut w0_minus_cs2[i], &w0[i], &cs2);
            poly_reduce(&mut w0_minus_cs2[i]);
            if poly_chknorm(&w0_minus_cs2[i], GAMMA2 - BETA) {
                r0_reject = true;
                break;
            }
        }
        if r0_reject {
            continue;
        }

        // Compute hints
        let mut h = [[0u8; N]; K];
        let mut hint_count = 0usize;
        let mut hint_reject = false;
        for i in 0..K {
            let mut ct0 = [0i32; N];
            poly_pointwise(&mut ct0, &cp, &t0_hat[i]);
            intt(&mut ct0);
            poly_reduce(&mut ct0);
            if poly_chknorm(&ct0, GAMMA2) {
                hint_reject = true;
                break;
            }
            let mut tmp = [0i32; N];
            poly_add(&mut tmp, &w0_minus_cs2[i], &ct0);
            for idx in 0..N {
                let bit = make_hint(tmp[idx], w1[i][idx]);
                h[i][idx] = bit;
                hint_count += bit as usize;
            }
        }
        if hint_reject || hint_count > OMEGA {
            continue;
        }

        return pack_sig(&c_tilde, &z_out, &h);
    }
}

/// Deterministic FIPS 204 ML-DSA-65 signing with empty context.
pub fn sign(sk: &[u8; SK_BYTES], msg: &[u8]) -> [u8; SIG_BYTES] {
    sign_with_ctx(sk, msg, &[], &[0u8; RNDBYTES])
}

/// FIPS 204 ML-DSA-65 Verification with explicit context.
pub fn verify_with_ctx(
    pk_bytes: &[u8; PK_BYTES],
    msg: &[u8],
    ctx: &[u8],
    sig_bytes: &[u8; SIG_BYTES],
) -> bool {
    if ctx.len() > 255 {
        return false;
    }
    let mut tr = [0u8; TR_BYTES];
    crate::keccak::shake256(pk_bytes, &mut tr);
    let mu = compute_mu(&tr, msg, ctx);
    verify_internal_mu(pk_bytes, &mu, sig_bytes)
}

/// FIPS 204 ML-DSA-65 Internal Verification directly over precomputed 64-byte representative `mu`.
pub fn verify_internal_mu(
    pk_bytes: &[u8; PK_BYTES],
    mu: &[u8; CRH_BYTES],
    sig_bytes: &[u8; SIG_BYTES],
) -> bool {
    let (c_tilde, mut z, h) = match unpack_sig(sig_bytes) {
        Some(v) => v,
        None => return false,
    };

    for poly in z.iter() {
        if poly_chknorm(poly, GAMMA1 - BETA) {
            return false;
        }
    }

    let (rho, mut t1) = unpack_pk(pk_bytes);
    let mu = *mu;

    let mut cp = poly_challenge(&c_tilde);
    ntt(&mut cp);

    let mat = expand_mat(&rho);
    for poly in z.iter_mut() {
        ntt(poly);
    }

    let mut w1_packed = [0u8; K * POLYW1_PACKED_BYTES];
    for i in 0..K {
        let mut acc = [0i32; N];
        let mut prod = [0i32; N];
        for j in 0..L {
            poly_pointwise(&mut prod, &mat[i][j], &z[j]);
            for idx in 0..N {
                acc[idx] += prod[idx];
            }
        }

        poly_shiftl(&mut t1[i]);
        ntt(&mut t1[i]);
        let mut ct1 = [0i32; N];
        poly_pointwise(&mut ct1, &cp, &t1[i]);
        for idx in 0..N {
            acc[idx] -= ct1[idx];
        }
        poly_reduce(&mut acc);
        intt(&mut acc);
        poly_caddq(&mut acc);

        let mut w1_i = [0i32; N];
        for idx in 0..N {
            w1_i[idx] = use_hint(acc[idx], h[i][idx]);
        }
        polyw1_pack(
            &mut w1_packed[i * POLYW1_PACKED_BYTES..(i + 1) * POLYW1_PACKED_BYTES],
            &w1_i,
        );
    }

    let mut c_tilde_check = [0u8; CTILDE_BYTES];
    {
        let mut xof = Shake256::new();
        xof.absorb(&mu);
        xof.absorb(&w1_packed);
        xof.finalize();
        xof.squeeze(&mut c_tilde_check);
    }

    // Constant-time byte comparison
    let mut diff = 0u8;
    for i in 0..CTILDE_BYTES {
        diff |= c_tilde[i] ^ c_tilde_check[i];
    }
    diff == 0
}

/// FIPS 204 ML-DSA-65 Verification with empty context.
pub fn verify(pk: &[u8; PK_BYTES], msg: &[u8], sig: &[u8; SIG_BYTES]) -> bool {
    verify_with_ctx(pk, msg, &[], sig)
}

/// Pre-expanded ML-DSA-65 public key for high-throughput batch verification
/// (amortizes `ExpandA(rho)`, `tr = SHAKE256(pk)`, and `NTT(t1 * 2^d)` across signatures).
pub struct ExpandedPublicKey {
    tr: [u8; TR_BYTES],
    mat: [[[i32; N]; L]; K],
    t1_hat: [[i32; N]; K],
}

impl ExpandedPublicKey {
    pub fn from_bytes(pk_bytes: &[u8; PK_BYTES]) -> Self {
        let (rho, mut t1) = unpack_pk(pk_bytes);
        let mut tr = [0u8; TR_BYTES];
        crate::keccak::shake256(pk_bytes, &mut tr);
        let mat = expand_mat(&rho);
        for p in t1.iter_mut() {
            poly_shiftl(p);
            ntt(p);
        }
        Self {
            tr,
            mat,
            t1_hat: t1,
        }
    }

    /// Verifies a signature against this pre-expanded public key.
    pub fn verify_with_ctx(&self, msg: &[u8], ctx: &[u8], sig_bytes: &[u8; SIG_BYTES]) -> bool {
        if ctx.len() > 255 {
            return false;
        }
        let (c_tilde, mut z, h) = match unpack_sig(sig_bytes) {
            Some(v) => v,
            None => return false,
        };
        for poly in z.iter() {
            if poly_chknorm(poly, GAMMA1 - BETA) {
                return false;
            }
        }
        let mu = compute_mu(&self.tr, msg, ctx);
        let mut cp = poly_challenge(&c_tilde);
        ntt(&mut cp);
        for poly in z.iter_mut() {
            ntt(poly);
        }

        let mut w1_packed = [0u8; K * POLYW1_PACKED_BYTES];
        for i in 0..K {
            let mut acc = [0i32; N];
            let mut prod = [0i32; N];
            for j in 0..L {
                poly_pointwise(&mut prod, &self.mat[i][j], &z[j]);
                for idx in 0..N {
                    acc[idx] += prod[idx];
                }
            }
            let mut ct1 = [0i32; N];
            poly_pointwise(&mut ct1, &cp, &self.t1_hat[i]);
            for idx in 0..N {
                acc[idx] -= ct1[idx];
            }
            poly_reduce(&mut acc);
            intt(&mut acc);
            poly_caddq(&mut acc);

            let mut w1_i = [0i32; N];
            for idx in 0..N {
                w1_i[idx] = use_hint(acc[idx], h[i][idx]);
            }
            polyw1_pack(
                &mut w1_packed[i * POLYW1_PACKED_BYTES..(i + 1) * POLYW1_PACKED_BYTES],
                &w1_i,
            );
        }

        let mut c_tilde_check = [0u8; CTILDE_BYTES];
        {
            let mut xof = Shake256::new();
            xof.absorb(&mu);
            xof.absorb(&w1_packed);
            xof.finalize();
            xof.squeeze(&mut c_tilde_check);
        }
        let mut diff = 0u8;
        for i in 0..CTILDE_BYTES {
            diff |= c_tilde[i] ^ c_tilde_check[i];
        }
        diff == 0
    }
}

/// Batch verifies a slice of `(pk, msg, sig)` tuples; returns `true` iff all signatures are valid.
pub fn verify_batch(items: &[(&[u8; PK_BYTES], &[u8], &[u8; SIG_BYTES])]) -> bool {
    let mut all_ok = true;
    for &(pk, msg, sig) in items {
        all_ok &= verify(pk, msg, sig);
    }
    all_ok
}

/// Batch verifies multiple `(msg, sig)` pairs under a single public key using pre-expanded matrix `A`.
pub fn verify_batch_same_pk(pk: &[u8; PK_BYTES], items: &[(&[u8], &[u8; SIG_BYTES])]) -> bool {
    let expanded = ExpandedPublicKey::from_bytes(pk);
    let mut all_ok = true;
    for &(msg, sig) in items {
        all_ok &= expanded.verify_with_ctx(msg, &[], sig);
    }
    all_ok
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn zetas_match_fips204_reference() {
        assert_eq!(ZETAS[0], 0);
        assert_eq!(ZETAS[1], 25847);
        assert_eq!(ZETAS[2], -2608894);
        assert_eq!(ZETAS[3], -518909);
        assert_eq!(ZETAS[4], 237124);
        assert_eq!(ZETAS[5], -777960);
        assert_eq!(PK_BYTES, 1952);
        assert_eq!(SK_BYTES, 4032);
        assert_eq!(SIG_BYTES, 3309);
    }

    #[test]
    fn ntt_intt_roundtrip_scalar() {
        let mut a = [0i32; N];
        let mut state: u64 = 0x1234_5678_9ABC_DEF0;
        for coeff in a.iter_mut() {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            *coeff = ((state >> 33) as i32) % Q;
        }
        let orig = a;
        ntt_scalar(&mut a);
        intt_scalar(&mut a);
        // intt_scalar leaves output scaled by R = 2^32 mod Q; multiply by 1 in Montgomery form to unscale
        for i in 0..N {
            let unscaled = freeze(montgomery_reduce(a[i] as i64));
            assert_eq!(unscaled, freeze(orig[i]), "mismatch at coeff {}", i);
        }
    }

    #[cfg(target_arch = "x86_64")]
    #[test]
    fn ntt_intt_avx2_bit_exact_parity() {
        if !is_x86_feature_detected!("avx2") {
            return;
        }
        let mut state: u64 = 0xDEAD_BEEF_CAFE_BABE;
        for _ in 0..64 {
            let mut a_scalar = [0i32; N];
            for coeff in a_scalar.iter_mut() {
                state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                let v = ((state >> 32) as i32) % (2 * Q) - Q;
                *coeff = v;
            }
            let mut a_avx2 = a_scalar;

            ntt_scalar(&mut a_scalar);
            unsafe { ntt_avx2(&mut a_avx2) };
            assert_eq!(a_scalar, a_avx2, "ML-DSA-65 forward NTT scalar vs AVX2 mismatch");

            intt_scalar(&mut a_scalar);
            unsafe { intt_avx2(&mut a_avx2) };
            assert_eq!(a_scalar, a_avx2, "ML-DSA-65 inverse NTT scalar vs AVX2 mismatch");
        }
    }

    #[test]
    fn mldsa65_roundtrip_and_tamper_resistance() {
        let seed = [0x42u8; SEED_BYTES];
        let (pk, sk) = keygen(&seed);
        let msg = b"NIST FIPS 204 ML-DSA-65 pure-Rust AVX2 verification test vector";
        let sig = sign(&sk, msg);

        assert!(verify(&pk, msg, &sig), "valid ML-DSA-65 signature failed");

        // Batch verification (generic + same-pk)
        let msg2 = b"Second message for batch verification";
        let sig2 = sign(&sk, msg2);
        assert!(verify_batch(&[(&pk, msg, &sig), (&pk, msg2, &sig2)]));
        assert!(verify_batch_same_pk(&pk, &[(msg, &sig), (msg2, &sig2)]));

        // 1-bit flip in message MUST fail
        let mut bad_msg = msg.to_vec();
        bad_msg[0] ^= 0x01;
        assert!(!verify(&pk, &bad_msg, &sig), "1-bit msg tamper accepted!");

        // 1-bit flip in signature (c_tilde, z, and hint regions) MUST fail
        for &offset in &[0usize, 47, 48, 1500, SIG_BYTES - 1] {
            let mut bad_sig = sig;
            bad_sig[offset] ^= 0x01;
            assert!(
                !verify(&pk, msg, &bad_sig),
                "1-bit sig tamper at offset {} accepted!",
                offset
            );
        }

        // 1-bit flip in public key (rho and t1) MUST fail
        for &offset in &[0usize, 31, 32, 1000, PK_BYTES - 1] {
            let mut bad_pk = pk;
            bad_pk[offset] ^= 0x01;
            assert!(
                !verify(&bad_pk, msg, &sig),
                "1-bit pk tamper at offset {} accepted!",
                offset
            );
        }
    }
}
