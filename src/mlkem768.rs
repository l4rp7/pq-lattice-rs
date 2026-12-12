//! Exact NIST FIPS 203 ML-KEM-768 (Kyber-768) implementation in pure Rust (zero dependencies).
//!
//! Parameters (NIST FIPS 203 Table 2 — ML-KEM-768, NIST Security Category 3):
//! - `N = 256`, `Q = 3329`, `K = 3`
//! - `ETA1 = 2`, `ETA2 = 2`, `DU = 10`, `DV = 4`
//! - `EK_BYTES = 1184`, `DK_BYTES = 2400`, `CT_BYTES = 1088`, `SS_BYTES = 32`
//!
//! Features:
//! - Exact Montgomery (`QINV = -3327`, `R = 2^16`) and Barrett (`V = 20159`) modular arithmetic
//! - Scalar Cooley-Tukey NTT / Gentleman-Sande INTT over `Z_3329[X]/(X^256 + 1)`
//! - Bit-for-bit identical 16-lane `i16` x86_64 AVX2 SIMD NTT / INTT
//! - Full FIPS 203 KeyGen, Encaps, Decaps (constant-time implicit rejection),
//!   Encapsulation Key Check (§7.2), and Decapsulation Key Check (§7.3)

use crate::keccak::{sha3_256, Sha3_512, Shake128, Shake256};

pub const N: usize = 256;
pub const Q: i16 = 3329;
pub const QINV: i16 = -3327; // q^(-1) mod 2^16
pub const BARRETT_V: i32 = 20159; // floor((2^26 + q/2) / q)
pub const MONT_R2: i16 = 1353; // 2^32 mod 3329
pub const F_STD: i16 = 512; // 2^16 * 128^(-1) mod 3329 (standard-domain INTT scale)
pub const K: usize = 3;
pub const ETA1: usize = 2;
pub const ETA2: usize = 2;
pub const DU: usize = 10;
pub const DV: usize = 4;

pub const POLY_BYTES: usize = 384; // 12 bits * 256 / 8
pub const POLYVEC_BYTES: usize = K * POLY_BYTES; // 1152
pub const POLYCOMPRESSEDU_BYTES: usize = 320; // 10 bits * 256 / 8
pub const POLYCOMPRESSEDV_BYTES: usize = 128; // 4 bits * 256 / 8

pub const SEED_BYTES: usize = 32;
pub const EK_BYTES: usize = POLYVEC_BYTES + SEED_BYTES; // 1184
pub const DK_BYTES: usize = POLYVEC_BYTES + EK_BYTES + 32 + 32; // 2400
pub const CT_BYTES: usize = K * POLYCOMPRESSEDU_BYTES + POLYCOMPRESSEDV_BYTES; // 1088
pub const SS_BYTES: usize = 32;

const fn bitrev7(mut x: usize) -> usize {
    let mut r = 0usize;
    let mut i = 0;
    while i < 7 {
        r = (r << 1) | (x & 1);
        x >>= 1;
        i += 1;
    }
    r
}

const fn pow_mod_q(mut base: i64, mut exp: usize) -> i64 {
    let mut acc = 1i64;
    let q = Q as i64;
    while exp > 0 {
        if (exp & 1) != 0 {
            acc = (acc * base) % q;
        }
        base = (base * base) % q;
        exp >>= 1;
    }
    acc
}

const fn build_zetas() -> [i16; 128] {
    let mut out = [0i16; 128];
    let q = Q as i64;
    let mut i = 0usize;
    while i < 128 {
        let z = (pow_mod_q(17, bitrev7(i)) * 65536) % q;
        let signed = if z > q / 2 { z - q } else { z };
        out[i] = signed as i16;
        i += 1;
    }
    out
}

/// Bit-reversed powers of zeta = 17 in Montgomery domain (`zeta^br7(i) * 2^16 mod 3329`).
pub const ZETAS: [i16; 128] = build_zetas();

/// Montgomery reduction: computes `a * 2^(-16) mod Q` in `(-Q, Q)`.
#[inline(always)]
pub fn montgomery_reduce(a: i32) -> i16 {
    let t = (a as i16).wrapping_mul(QINV);
    ((a - (t as i32) * (Q as i32)) >> 16) as i16
}

/// Montgomery multiplication: computes `a * b * 2^(-16) mod Q`.
#[inline(always)]
pub fn fqmul(a: i16, b: i16) -> i16 {
    montgomery_reduce((a as i32) * (b as i32))
}

/// Barrett reduction: maps any `i16` to canonical centered representative in `[-(Q-1)/2, (Q-1)/2]`.
#[inline(always)]
pub fn barrett_reduce(a: i16) -> i16 {
    let t = ((BARRETT_V * (a as i32) + (1 << 25)) >> 26) as i16;
    a.wrapping_sub(t.wrapping_mul(Q))
}

/// Constant-time canonical reduction to `[0, Q-1]`.
#[inline(always)]
pub fn csubq_freeze(a: i16) -> u16 {
    let mut r = barrett_reduce(a);
    r += (r >> 15) & Q;
    let r2 = r - Q;
    r = r2 + ((r2 >> 15) & Q);
    r as u16
}

/// Scalar forward Cooley-Tukey NTT over `Z_3329[X]/(X^256 + 1)`.
pub fn ntt_scalar(r: &mut [i16; N]) {
    let mut k: usize = 1;
    let mut len: usize = 128;
    while len >= 2 {
        let mut start = 0usize;
        while start < N {
            let zeta = ZETAS[k];
            k += 1;
            for j in start..(start + len) {
                let t = fqmul(zeta, r[j + len]);
                r[j + len] = r[j].wrapping_sub(t);
                r[j] = r[j].wrapping_add(t);
            }
            start += 2 * len;
        }
        len >>= 1;
    }
}

/// Scalar inverse Gentleman-Sande NTT over `Z_3329[X]/(X^256 + 1)` (standard domain output).
pub fn intt_scalar(r: &mut [i16; N]) {
    let mut k: usize = 127;
    let mut len: usize = 2;
    while len <= 128 {
        let mut start = 0usize;
        while start < N {
            let zeta = ZETAS[k];
            k -= 1;
            for j in start..(start + len) {
                let t = r[j];
                r[j] = barrett_reduce(t.wrapping_add(r[j + len]));
                r[j + len] = r[j + len].wrapping_sub(t);
                r[j + len] = fqmul(zeta, r[j + len]);
            }
            start += 2 * len;
        }
        len <<= 1;
    }
    for c in r.iter_mut() {
        *c = fqmul(*c, F_STD);
    }
}

#[cfg(target_arch = "x86_64")]
mod avx2_impl {
    use super::*;
    use core::arch::x86_64::*;

    /// 16-lane `i16` AVX2 Montgomery multiplication, bit-for-bit identical to `fqmul`.
    #[target_feature(enable = "avx2")]
    #[inline]
    unsafe fn fqmul_avx2(a: __m256i, b: __m256i, q: __m256i, qinv: __m256i) -> __m256i {
        let ab_lo = _mm256_mullo_epi16(a, b);
        let ab_hi = _mm256_mulhi_epi16(a, b);
        let t = _mm256_mullo_epi16(ab_lo, qinv);
        let tq_hi = _mm256_mulhi_epi16(t, q);
        _mm256_sub_epi16(ab_hi, tq_hi)
    }

    /// 16-lane `i16` AVX2 Barrett reduction, bit-for-bit identical to `barrett_reduce`.
    #[target_feature(enable = "avx2")]
    #[inline]
    unsafe fn barrett_reduce_avx2(a: __m256i, q: __m256i, v: __m256i, half: __m256i) -> __m256i {
        let hi = _mm256_mulhi_epi16(a, v);
        let t = _mm256_srai_epi16(_mm256_add_epi16(hi, half), 10);
        let tq = _mm256_mullo_epi16(t, q);
        _mm256_sub_epi16(a, tq)
    }

    /// Bit-for-bit identical 16-lane AVX2 forward NTT for ML-KEM-768.
    #[target_feature(enable = "avx2")]
    pub unsafe fn ntt_avx2_inner(r: &mut [i16; N]) {
        let q = _mm256_set1_epi16(Q);
        let qinv = _mm256_set1_epi16(QINV);
        let ptr = r.as_mut_ptr();

        // Layers len = 128, 64, 32, 16 (stride >= 16: pure vector butterflies, zero shuffles)
        let mut k = 1usize;
        let mut len = 128usize;
        while len >= 16 {
            let mut start = 0usize;
            while start < N {
                let zv = _mm256_set1_epi16(ZETAS[k]);
                k += 1;
                let mut j = start;
                while j < start + len {
                    let a = _mm256_loadu_si256(ptr.add(j) as *const __m256i);
                    let b = _mm256_loadu_si256(ptr.add(j + len) as *const __m256i);
                    let t = fqmul_avx2(zv, b, q, qinv);
                    _mm256_storeu_si256(ptr.add(j) as *mut __m256i, _mm256_add_epi16(a, t));
                    _mm256_storeu_si256(ptr.add(j + len) as *mut __m256i, _mm256_sub_epi16(a, t));
                    j += 16;
                }
                start += 2 * len;
            }
            len >>= 1;
        }

        // Layer len = 8: 16 butterflies across 8 pairs of 16-element vectors (in-lane 128-bit swap)
        {
            let mut start = 0usize;
            while start < N {
                let z0 = ZETAS[k];
                let z1 = ZETAS[k + 1];
                k += 2;
                let v0 = _mm256_loadu_si256(ptr.add(start) as *const __m256i);
                let v1 = _mm256_loadu_si256(ptr.add(start + 16) as *const __m256i);
                let a = _mm256_permute2x128_si256(v0, v1, 0x20);
                let b = _mm256_permute2x128_si256(v0, v1, 0x31);
                let zv = _mm256_set_epi16(
                    z1, z1, z1, z1, z1, z1, z1, z1, z0, z0, z0, z0, z0, z0, z0, z0,
                );
                let t = fqmul_avx2(zv, b, q, qinv);
                let lo = _mm256_add_epi16(a, t);
                let hi = _mm256_sub_epi16(a, t);
                _mm256_storeu_si256(
                    ptr.add(start) as *mut __m256i,
                    _mm256_permute2x128_si256(lo, hi, 0x20),
                );
                _mm256_storeu_si256(
                    ptr.add(start + 16) as *mut __m256i,
                    _mm256_permute2x128_si256(lo, hi, 0x31),
                );
                start += 32;
            }
        }

        // Layer len = 4: 64-bit unpack butterflies across pairs of 16-element vectors
        {
            let mut start = 0usize;
            while start < N {
                let z0 = ZETAS[k];
                let z1 = ZETAS[k + 1];
                let z2 = ZETAS[k + 2];
                let z3 = ZETAS[k + 3];
                k += 4;
                let v0 = _mm256_loadu_si256(ptr.add(start) as *const __m256i);
                let v1 = _mm256_loadu_si256(ptr.add(start + 16) as *const __m256i);
                // v0 = [L0, H0 | L1, H1], v1 = [L2, H2 | L3, H3]
                // a  = [L0, L2 | L1, L3], b  = [H0, H2 | H1, H3]
                let a = _mm256_unpacklo_epi64(v0, v1);
                let b = _mm256_unpackhi_epi64(v0, v1);
                let zv = _mm256_set_epi16(
                    z3, z3, z3, z3, z1, z1, z1, z1, z2, z2, z2, z2, z0, z0, z0, z0,
                );
                let t = fqmul_avx2(zv, b, q, qinv);
                let lo = _mm256_add_epi16(a, t);
                let hi = _mm256_sub_epi16(a, t);
                _mm256_storeu_si256(
                    ptr.add(start) as *mut __m256i,
                    _mm256_unpacklo_epi64(lo, hi),
                );
                _mm256_storeu_si256(
                    ptr.add(start + 16) as *mut __m256i,
                    _mm256_unpackhi_epi64(lo, hi),
                );
                start += 32;
            }
        }

        // Layer len = 2: 32-bit shuffle_ps / unpacklo_epi32 butterflies across pairs of 16-element vectors
        {
            let mut start = 0usize;
            while start < N {
                let z0 = ZETAS[k];
                let z1 = ZETAS[k + 1];
                let z2 = ZETAS[k + 2];
                let z3 = ZETAS[k + 3];
                let z4 = ZETAS[k + 4];
                let z5 = ZETAS[k + 5];
                let z6 = ZETAS[k + 6];
                let z7 = ZETAS[k + 7];
                k += 8;
                let v0 = _mm256_loadu_si256(ptr.add(start) as *const __m256i);
                let v1 = _mm256_loadu_si256(ptr.add(start + 16) as *const __m256i);
                let v0f = _mm256_castsi256_ps(v0);
                let v1f = _mm256_castsi256_ps(v1);
                // a = [v0.0, v0.2, v1.0, v1.2 | v0.4, v0.6, v1.4, v1.6]
                // b = [v0.1, v0.3, v1.1, v1.3 | v0.5, v0.7, v1.5, v1.7]
                let a = _mm256_castps_si256(_mm256_shuffle_ps(v0f, v1f, 0x88));
                let b = _mm256_castps_si256(_mm256_shuffle_ps(v0f, v1f, 0xDD));
                let zv = _mm256_set_epi16(
                    z7, z7, z6, z6, z3, z3, z2, z2, z5, z5, z4, z4, z1, z1, z0, z0,
                );
                let t = fqmul_avx2(zv, b, q, qinv);
                let lo = _mm256_add_epi16(a, t);
                let hi = _mm256_sub_epi16(a, t);
                _mm256_storeu_si256(
                    ptr.add(start) as *mut __m256i,
                    _mm256_unpacklo_epi32(lo, hi),
                );
                _mm256_storeu_si256(
                    ptr.add(start + 16) as *mut __m256i,
                    _mm256_unpackhi_epi32(lo, hi),
                );
                start += 32;
            }
        }
    }

    /// Bit-for-bit identical 16-lane AVX2 inverse NTT for ML-KEM-768 (standard domain output).
    #[target_feature(enable = "avx2")]
    pub unsafe fn intt_avx2_inner(r: &mut [i16; N]) {
        let q = _mm256_set1_epi16(Q);
        let qinv = _mm256_set1_epi16(QINV);
        let bv = _mm256_set1_epi16(BARRETT_V as i16);
        let bhalf = _mm256_set1_epi16(1 << 9);
        let ptr = r.as_mut_ptr();

        let mut k = 127usize;

        // Layer len = 2
        {
            let mut start = 0usize;
            while start < N {
                let z0 = ZETAS[k];
                let z1 = ZETAS[k - 1];
                let z2 = ZETAS[k - 2];
                let z3 = ZETAS[k - 3];
                let z4 = ZETAS[k - 4];
                let z5 = ZETAS[k - 5];
                let z6 = ZETAS[k - 6];
                let z7 = ZETAS[k - 7];
                k -= 8;
                let v0 = _mm256_loadu_si256(ptr.add(start) as *const __m256i);
                let v1 = _mm256_loadu_si256(ptr.add(start + 16) as *const __m256i);
                let v0f = _mm256_castsi256_ps(v0);
                let v1f = _mm256_castsi256_ps(v1);
                let a = _mm256_castps_si256(_mm256_shuffle_ps(v0f, v1f, 0x88));
                let b = _mm256_castps_si256(_mm256_shuffle_ps(v0f, v1f, 0xDD));
                let zv = _mm256_set_epi16(
                    z7, z7, z6, z6, z3, z3, z2, z2, z5, z5, z4, z4, z1, z1, z0, z0,
                );
                let lo = barrett_reduce_avx2(_mm256_add_epi16(a, b), q, bv, bhalf);
                let hi = fqmul_avx2(zv, _mm256_sub_epi16(b, a), q, qinv);
                _mm256_storeu_si256(
                    ptr.add(start) as *mut __m256i,
                    _mm256_unpacklo_epi32(lo, hi),
                );
                _mm256_storeu_si256(
                    ptr.add(start + 16) as *mut __m256i,
                    _mm256_unpackhi_epi32(lo, hi),
                );
                start += 32;
            }
        }

        // Layer len = 4
        {
            let mut start = 0usize;
            while start < N {
                let z0 = ZETAS[k];
                let z1 = ZETAS[k - 1];
                let z2 = ZETAS[k - 2];
                let z3 = ZETAS[k - 3];
                k -= 4;
                let v0 = _mm256_loadu_si256(ptr.add(start) as *const __m256i);
                let v1 = _mm256_loadu_si256(ptr.add(start + 16) as *const __m256i);
                let a = _mm256_unpacklo_epi64(v0, v1);
                let b = _mm256_unpackhi_epi64(v0, v1);
                let zv = _mm256_set_epi16(
                    z3, z3, z3, z3, z1, z1, z1, z1, z2, z2, z2, z2, z0, z0, z0, z0,
                );
                let lo = barrett_reduce_avx2(_mm256_add_epi16(a, b), q, bv, bhalf);
                let hi = fqmul_avx2(zv, _mm256_sub_epi16(b, a), q, qinv);
                _mm256_storeu_si256(
                    ptr.add(start) as *mut __m256i,
                    _mm256_unpacklo_epi64(lo, hi),
                );
                _mm256_storeu_si256(
                    ptr.add(start + 16) as *mut __m256i,
                    _mm256_unpackhi_epi64(lo, hi),
                );
                start += 32;
            }
        }

        // Layer len = 8
        {
            let mut start = 0usize;
            while start < N {
                let z0 = ZETAS[k];
                let z1 = ZETAS[k - 1];
                k -= 2;
                let v0 = _mm256_loadu_si256(ptr.add(start) as *const __m256i);
                let v1 = _mm256_loadu_si256(ptr.add(start + 16) as *const __m256i);
                let a = _mm256_permute2x128_si256(v0, v1, 0x20);
                let b = _mm256_permute2x128_si256(v0, v1, 0x31);
                let zv = _mm256_set_epi16(
                    z1, z1, z1, z1, z1, z1, z1, z1, z0, z0, z0, z0, z0, z0, z0, z0,
                );
                let lo = barrett_reduce_avx2(_mm256_add_epi16(a, b), q, bv, bhalf);
                let hi = fqmul_avx2(zv, _mm256_sub_epi16(b, a), q, qinv);
                _mm256_storeu_si256(
                    ptr.add(start) as *mut __m256i,
                    _mm256_permute2x128_si256(lo, hi, 0x20),
                );
                _mm256_storeu_si256(
                    ptr.add(start + 16) as *mut __m256i,
                    _mm256_permute2x128_si256(lo, hi, 0x31),
                );
                start += 32;
            }
        }

        // Layers len = 16, 32, 64, 128
        let mut len = 16usize;
        while len <= 128 {
            let mut start = 0usize;
            while start < N {
                let zv = _mm256_set1_epi16(ZETAS[k]);
                k = k.saturating_sub(1);
                let mut j = start;
                while j < start + len {
                    let a = _mm256_loadu_si256(ptr.add(j) as *const __m256i);
                    let b = _mm256_loadu_si256(ptr.add(j + len) as *const __m256i);
                    let lo = barrett_reduce_avx2(_mm256_add_epi16(a, b), q, bv, bhalf);
                    let hi = fqmul_avx2(zv, _mm256_sub_epi16(b, a), q, qinv);
                    _mm256_storeu_si256(ptr.add(j) as *mut __m256i, lo);
                    _mm256_storeu_si256(ptr.add(j + len) as *mut __m256i, hi);
                    j += 16;
                }
                start += 2 * len;
            }
            len <<= 1;
        }

        // Final 1/128 scaling in Montgomery arithmetic (`fqmul(c, F_STD)`)
        let fv = _mm256_set1_epi16(F_STD);
        let mut j = 0usize;
        while j < N {
            let v = _mm256_loadu_si256(ptr.add(j) as *const __m256i);
            _mm256_storeu_si256(ptr.add(j) as *mut __m256i, fqmul_avx2(v, fv, q, qinv));
            j += 16;
        }
    }
}

/// Forward NTT with automatic runtime x86_64 AVX2 dispatch.
#[inline]
pub fn ntt(a: &mut [i16; N]) {
    #[cfg(target_arch = "x86_64")]
    {
        if is_x86_feature_detected!("avx2") {
            unsafe { avx2_impl::ntt_avx2_inner(a) };
            return;
        }
    }
    ntt_scalar(a);
}

/// Inverse NTT with automatic runtime x86_64 AVX2 dispatch.
#[inline]
pub fn intt(a: &mut [i16; N]) {
    #[cfg(target_arch = "x86_64")]
    {
        if is_x86_feature_detected!("avx2") {
            unsafe { avx2_impl::intt_avx2_inner(a) };
            return;
        }
    }
    intt_scalar(a);
}

/// Explicit x86_64 AVX2 forward NTT (caller must ensure AVX2 support).
#[cfg(target_arch = "x86_64")]
pub unsafe fn ntt_avx2(a: &mut [i16; N]) {
    avx2_impl::ntt_avx2_inner(a);
}

/// Explicit x86_64 AVX2 inverse NTT (caller must ensure AVX2 support).
#[cfg(target_arch = "x86_64")]
pub unsafe fn intt_avx2(a: &mut [i16; N]) {
    avx2_impl::intt_avx2_inner(a);
}

#[inline(always)]
fn basemul_pair(r: &mut [i16; 2], a: &[i16; 2], b: &[i16; 2], zeta: i16) {
    r[0] = fqmul(a[1], b[1]);
    r[0] = fqmul(r[0], zeta);
    r[0] = r[0].wrapping_add(fqmul(a[0], b[0]));
    r[1] = fqmul(a[0], b[1]).wrapping_add(fqmul(a[1], b[0]));
}

/// Multiplies two polynomials in NTT domain, producing result scaled by `R^-1`.
fn poly_basemul_montgomery(r: &mut [i16; N], a: &[i16; N], b: &[i16; N]) {
    for i in 0..(N / 4) {
        let mut t0 = [0i16; 2];
        let mut t1 = [0i16; 2];
        basemul_pair(
            &mut t0,
            &[a[4 * i], a[4 * i + 1]],
            &[b[4 * i], b[4 * i + 1]],
            ZETAS[64 + i],
        );
        basemul_pair(
            &mut t1,
            &[a[4 * i + 2], a[4 * i + 3]],
            &[b[4 * i + 2], b[4 * i + 3]],
            -ZETAS[64 + i],
        );
        r[4 * i] = t0[0];
        r[4 * i + 1] = t0[1];
        r[4 * i + 2] = t1[0];
        r[4 * i + 3] = t1[1];
    }
}

/// Dot product of two length-K NTT polynomial vectors, converted back out of `R^-1` scaling.
fn polyvec_basemul_acc(r: &mut [i16; N], a: &[[i16; N]; K], b: &[[i16; N]; K]) {
    let mut t = [0i16; N];
    poly_basemul_montgomery(r, &a[0], &b[0]);
    for i in 1..K {
        poly_basemul_montgomery(&mut t, &a[i], &b[i]);
        for j in 0..N {
            r[j] = r[j].wrapping_add(t[j]);
        }
    }
    for c in r.iter_mut() {
        *c = fqmul(barrett_reduce(*c), MONT_R2);
    }
}

fn poly_reduce(a: &mut [i16; N]) {
    for c in a.iter_mut() {
        *c = barrett_reduce(*c);
    }
}

/// FIPS 203 Algorithm 7 (`SampleNTT`): rejection-samples 256 coefficients in `[0, q-1]` from SHAKE128.
fn sample_ntt(rho: &[u8; 32], j: u8, i: u8) -> [i16; N] {
    let mut xof = Shake128::new();
    xof.absorb(rho);
    xof.absorb(&[j, i]);
    xof.finalize();

    let mut poly = [0i16; N];
    let mut ctr = 0usize;
    let mut buf = [0u8; Shake128::RATE];
    while ctr < N {
        xof.squeeze(&mut buf);
        let mut pos = 0usize;
        while ctr < N && pos + 3 <= buf.len() {
            let d1 = (buf[pos] as u16) | (((buf[pos + 1] & 0x0F) as u16) << 8);
            let d2 = ((buf[pos + 1] >> 4) as u16) | ((buf[pos + 2] as u16) << 4);
            pos += 3;
            if d1 < Q as u16 {
                poly[ctr] = d1 as i16;
                ctr += 1;
            }
            if d2 < Q as u16 && ctr < N {
                poly[ctr] = d2 as i16;
                ctr += 1;
            }
        }
    }
    poly
}

/// FIPS 203 Algorithm 8 (`SamplePolyCBD_2`) with `PRF_2(sigma, nonce) = SHAKE256(sigma || nonce, 128)`.
fn sample_poly_cbd2(sigma: &[u8; 32], nonce: u8) -> [i16; N] {
    let mut xof = Shake256::new();
    xof.absorb(sigma);
    xof.absorb(&[nonce]);
    xof.finalize();

    let mut buf = [0u8; 64 * ETA1]; // 128 bytes
    xof.squeeze(&mut buf);

    let mut poly = [0i16; N];
    for i in 0..(N / 8) {
        let t = u32::from_le_bytes([
            buf[4 * i],
            buf[4 * i + 1],
            buf[4 * i + 2],
            buf[4 * i + 3],
        ]);
        let d = (t & 0x5555_5555) + ((t >> 1) & 0x5555_5555);
        for j in 0..8 {
            let a = ((d >> (4 * j)) & 0x3) as i16;
            let b = ((d >> (4 * j + 2)) & 0x3) as i16;
            poly[8 * i + j] = a - b;
        }
    }
    poly
}

/// FIPS 203 `ByteEncode_12`: encodes 256 coefficients in `[0, q-1]` into 384 bytes.
fn byte_encode_12(poly: &[i16; N], out: &mut [u8]) {
    for i in 0..(N / 2) {
        let t0 = csubq_freeze(poly[2 * i]);
        let t1 = csubq_freeze(poly[2 * i + 1]);
        out[3 * i] = (t0 & 0xFF) as u8;
        out[3 * i + 1] = (((t0 >> 8) & 0x0F) | ((t1 & 0x0F) << 4)) as u8;
        out[3 * i + 2] = ((t1 >> 4) & 0xFF) as u8;
    }
}

/// FIPS 203 `ByteDecode_12`: decodes 384 bytes into 256 12-bit integers.
fn byte_decode_12(bytes: &[u8]) -> [i16; N] {
    let mut poly = [0i16; N];
    for i in 0..(N / 2) {
        let b0 = bytes[3 * i] as u16;
        let b1 = bytes[3 * i + 1] as u16;
        let b2 = bytes[3 * i + 2] as u16;
        poly[2 * i] = (b0 | ((b1 & 0x0F) << 8)) as i16;
        poly[2 * i + 1] = ((b1 >> 4) | (b2 << 4)) as i16;
    }
    poly
}

#[inline(always)]
fn compress_d(x: u16, d: u32) -> u16 {
    let num = ((x as u64) << d) + ((Q as u64) >> 1);
    ((num / (Q as u64)) & ((1u64 << d) - 1)) as u16
}

#[inline(always)]
fn decompress_d(y: u16, d: u32) -> i16 {
    (((y as u32) * (Q as u32) + (1u32 << (d - 1))) >> d) as i16
}

/// Encodes `u` vector (`K` polynomials compressed to `d_u = 10` bits each -> 960 bytes).
fn encode_u(u: &[[i16; N]; K], out: &mut [u8]) {
    for i in 0..K {
        let slice = &mut out[i * POLYCOMPRESSEDU_BYTES..(i + 1) * POLYCOMPRESSEDU_BYTES];
        for j in 0..(N / 4) {
            let t0 = compress_d(csubq_freeze(u[i][4 * j]), DU as u32);
            let t1 = compress_d(csubq_freeze(u[i][4 * j + 1]), DU as u32);
            let t2 = compress_d(csubq_freeze(u[i][4 * j + 2]), DU as u32);
            let t3 = compress_d(csubq_freeze(u[i][4 * j + 3]), DU as u32);
            slice[5 * j] = (t0 & 0xFF) as u8;
            slice[5 * j + 1] = (((t0 >> 8) & 0x03) | ((t1 & 0x3F) << 2)) as u8;
            slice[5 * j + 2] = (((t1 >> 6) & 0x0F) | ((t2 & 0x0F) << 4)) as u8;
            slice[5 * j + 3] = (((t2 >> 4) & 0x3F) | ((t3 & 0x03) << 6)) as u8;
            slice[5 * j + 4] = ((t3 >> 2) & 0xFF) as u8;
        }
    }
}

/// Decodes and decompresses `u` vector (960 bytes -> `K` polynomials).
fn decode_u(bytes: &[u8]) -> [[i16; N]; K] {
    let mut u = [[0i16; N]; K];
    for i in 0..K {
        let slice = &bytes[i * POLYCOMPRESSEDU_BYTES..(i + 1) * POLYCOMPRESSEDU_BYTES];
        for j in 0..(N / 4) {
            let b0 = slice[5 * j] as u16;
            let b1 = slice[5 * j + 1] as u16;
            let b2 = slice[5 * j + 2] as u16;
            let b3 = slice[5 * j + 3] as u16;
            let b4 = slice[5 * j + 4] as u16;
            let t0 = b0 | ((b1 & 0x03) << 8);
            let t1 = (b1 >> 2) | ((b2 & 0x0F) << 6);
            let t2 = (b2 >> 4) | ((b3 & 0x3F) << 4);
            let t3 = (b3 >> 6) | (b4 << 2);
            u[i][4 * j] = decompress_d(t0, DU as u32);
            u[i][4 * j + 1] = decompress_d(t1, DU as u32);
            u[i][4 * j + 2] = decompress_d(t2, DU as u32);
            u[i][4 * j + 3] = decompress_d(t3, DU as u32);
        }
    }
    u
}

/// Encodes `v` polynomial compressed to `d_v = 4` bits (128 bytes).
fn encode_v(v: &[i16; N], out: &mut [u8]) {
    for j in 0..(N / 2) {
        let t0 = compress_d(csubq_freeze(v[2 * j]), DV as u32);
        let t1 = compress_d(csubq_freeze(v[2 * j + 1]), DV as u32);
        out[j] = ((t0 & 0x0F) | ((t1 & 0x0F) << 4)) as u8;
    }
}

/// Decodes and decompresses `v` polynomial (128 bytes).
fn decode_v(bytes: &[u8]) -> [i16; N] {
    let mut v = [0i16; N];
    for j in 0..(N / 2) {
        let b = bytes[j] as u16;
        v[2 * j] = decompress_d(b & 0x0F, DV as u32);
        v[2 * j + 1] = decompress_d((b >> 4) & 0x0F, DV as u32);
    }
    v
}

/// Decodes 32-byte message `m` to polynomial via `Decompress_1(ByteDecode_1(m))`.
fn poly_from_msg(m: &[u8; 32]) -> [i16; N] {
    let mut poly = [0i16; N];
    let half_q = ((Q as i32 + 1) / 2) as i16; // 1665
    for i in 0..32 {
        for b in 0..8 {
            let mask = -(((m[i] >> b) & 1) as i16);
            poly[8 * i + b] = mask & half_q;
        }
    }
    poly
}

/// Encodes polynomial to 32-byte message via `ByteEncode_1(Compress_1(w))`.
fn poly_to_msg(w: &[i16; N]) -> [u8; 32] {
    let mut msg = [0u8; 32];
    for i in 0..32 {
        let mut byte = 0u8;
        for b in 0..8 {
            let bit = compress_d(csubq_freeze(w[8 * i + b]), 1) as u8;
            byte |= bit << b;
        }
        msg[i] = byte;
    }
    msg
}

fn expand_matrix(rho: &[u8; 32], transpose: bool) -> [[[i16; N]; K]; K] {
    let mut mat = [[[0i16; N]; K]; K];
    for i in 0..K {
        for j in 0..K {
            mat[i][j] = if transpose {
                sample_ntt(rho, i as u8, j as u8)
            } else {
                sample_ntt(rho, j as u8, i as u8)
            };
        }
    }
    mat
}

/// FIPS 203 Algorithm 13 (`K-PKE.KeyGen`).
fn kpke_keygen(d: &[u8; 32]) -> ([u8; EK_BYTES], [u8; POLYVEC_BYTES]) {
    let mut g = Sha3_512::new();
    g.absorb(d);
    g.absorb(&[K as u8]);
    let rho_sigma = g.finalize();

    let mut rho = [0u8; 32];
    let mut sigma = [0u8; 32];
    rho.copy_from_slice(&rho_sigma[0..32]);
    sigma.copy_from_slice(&rho_sigma[32..64]);

    let a_hat = expand_matrix(&rho, false);

    let mut s = [[0i16; N]; K];
    let mut e = [[0i16; N]; K];
    for i in 0..K {
        s[i] = sample_poly_cbd2(&sigma, i as u8);
        e[i] = sample_poly_cbd2(&sigma, (K + i) as u8);
    }
    for p in s.iter_mut() {
        ntt(p);
    }
    for p in e.iter_mut() {
        ntt(p);
    }

    let mut t_hat = [[0i16; N]; K];
    for i in 0..K {
        polyvec_basemul_acc(&mut t_hat[i], &a_hat[i], &s);
        for j in 0..N {
            t_hat[i][j] = barrett_reduce(t_hat[i][j].wrapping_add(e[i][j]));
        }
    }

    let mut ek_pke = [0u8; EK_BYTES];
    let mut dk_pke = [0u8; POLYVEC_BYTES];
    for i in 0..K {
        byte_encode_12(&t_hat[i], &mut ek_pke[i * POLY_BYTES..(i + 1) * POLY_BYTES]);
        byte_encode_12(&s[i], &mut dk_pke[i * POLY_BYTES..(i + 1) * POLY_BYTES]);
    }
    ek_pke[POLYVEC_BYTES..EK_BYTES].copy_from_slice(&rho);
    (ek_pke, dk_pke)
}

/// FIPS 203 Algorithm 14 (`K-PKE.Encrypt`).
fn kpke_encrypt(ek: &[u8; EK_BYTES], m: &[u8; 32], r_seed: &[u8; 32]) -> [u8; CT_BYTES] {
    let mut t_hat = [[0i16; N]; K];
    for i in 0..K {
        t_hat[i] = byte_decode_12(&ek[i * POLY_BYTES..(i + 1) * POLY_BYTES]);
    }
    let mut rho = [0u8; 32];
    rho.copy_from_slice(&ek[POLYVEC_BYTES..EK_BYTES]);

    let a_t = expand_matrix(&rho, true);

    let mut y = [[0i16; N]; K];
    let mut e1 = [[0i16; N]; K];
    for i in 0..K {
        y[i] = sample_poly_cbd2(r_seed, i as u8);
        e1[i] = sample_poly_cbd2(r_seed, (K + i) as u8);
    }
    let e2 = sample_poly_cbd2(r_seed, (2 * K) as u8);

    for p in y.iter_mut() {
        ntt(p);
    }

    let mut u = [[0i16; N]; K];
    for i in 0..K {
        polyvec_basemul_acc(&mut u[i], &a_t[i], &y);
        intt(&mut u[i]);
        for j in 0..N {
            u[i][j] = barrett_reduce(u[i][j].wrapping_add(e1[i][j]));
        }
    }

    let mut v = [0i16; N];
    polyvec_basemul_acc(&mut v, &t_hat, &y);
    intt(&mut v);
    let mu = poly_from_msg(m);
    for j in 0..N {
        v[j] = barrett_reduce(v[j].wrapping_add(e2[j]).wrapping_add(mu[j]));
    }
    poly_reduce(&mut v);

    let mut ct = [0u8; CT_BYTES];
    encode_u(&u, &mut ct[0..K * POLYCOMPRESSEDU_BYTES]);
    encode_v(&v, &mut ct[K * POLYCOMPRESSEDU_BYTES..CT_BYTES]);
    ct
}

/// FIPS 203 Algorithm 15 (`K-PKE.Decrypt`).
fn kpke_decrypt(dk_pke: &[u8], ct: &[u8; CT_BYTES]) -> [u8; 32] {
    let mut u = decode_u(&ct[0..K * POLYCOMPRESSEDU_BYTES]);
    let v = decode_v(&ct[K * POLYCOMPRESSEDU_BYTES..CT_BYTES]);

    let mut s_hat = [[0i16; N]; K];
    for i in 0..K {
        s_hat[i] = byte_decode_12(&dk_pke[i * POLY_BYTES..(i + 1) * POLY_BYTES]);
    }
    for p in u.iter_mut() {
        ntt(p);
    }

    let mut s_dot_u = [0i16; N];
    polyvec_basemul_acc(&mut s_dot_u, &s_hat, &u);
    intt(&mut s_dot_u);

    let mut w = [0i16; N];
    for j in 0..N {
        w[j] = barrett_reduce(v[j].wrapping_sub(s_dot_u[j]));
    }
    poly_to_msg(&w)
}

/// FIPS 203 §7.2 Encapsulation Key Modulus Check: verifies every 12-bit coefficient is `< Q`.
pub fn encapsulation_key_check(ek: &[u8; EK_BYTES]) -> bool {
    let mut bad = 0u16;
    for i in 0..(POLYVEC_BYTES / 3) {
        let b0 = ek[3 * i] as u16;
        let b1 = ek[3 * i + 1] as u16;
        let b2 = ek[3 * i + 2] as u16;
        let c0 = b0 | ((b1 & 0x0F) << 8);
        let c1 = (b1 >> 4) | (b2 << 4);
        bad |= ((c0 >= Q as u16) as u16) | ((c1 >= Q as u16) as u16);
    }
    bad == 0
}

/// FIPS 203 §7.3 Decapsulation Key Hash Check: verifies `H(ek) == dk[768*k+32 .. 768*k+64]`.
pub fn decapsulation_key_check(dk: &[u8; DK_BYTES]) -> bool {
    let ek_slice = &dk[POLYVEC_BYTES..POLYVEC_BYTES + EK_BYTES];
    let h_stored = &dk[POLYVEC_BYTES + EK_BYTES..POLYVEC_BYTES + EK_BYTES + 32];
    let h_calc = sha3_256(ek_slice);
    let mut diff = 0u8;
    for i in 0..32 {
        diff |= h_calc[i] ^ h_stored[i];
    }
    diff == 0
}

/// FIPS 203 Algorithm 16 (`ML-KEM.KeyGen_internal`): deterministic keygen from `(d, z)`.
pub fn keygen_internal(d: &[u8; SEED_BYTES], z: &[u8; SEED_BYTES]) -> ([u8; EK_BYTES], [u8; DK_BYTES]) {
    let (ek, dk_pke) = kpke_keygen(d);
    let h_ek = sha3_256(&ek);
    let mut dk = [0u8; DK_BYTES];
    dk[0..POLYVEC_BYTES].copy_from_slice(&dk_pke);
    dk[POLYVEC_BYTES..POLYVEC_BYTES + EK_BYTES].copy_from_slice(&ek);
    dk[POLYVEC_BYTES + EK_BYTES..POLYVEC_BYTES + EK_BYTES + 32].copy_from_slice(&h_ek);
    dk[POLYVEC_BYTES + EK_BYTES + 32..DK_BYTES].copy_from_slice(z);
    (ek, dk)
}

/// FIPS 203 Algorithm 17 (`ML-KEM.Encaps_internal`): deterministic encapsulation from `(ek, m)`.
/// Validates `encapsulation_key_check(ek)` before encapsulating.
pub fn encaps_internal(
    ek: &[u8; EK_BYTES],
    m: &[u8; SEED_BYTES],
) -> Result<([u8; CT_BYTES], [u8; SS_BYTES]), &'static str> {
    if !encapsulation_key_check(ek) {
        return Err("FIPS 203 encapsulation key modulus check failed");
    }
    let h_ek = sha3_256(ek);
    let mut g = Sha3_512::new();
    g.absorb(m);
    g.absorb(&h_ek);
    let kr = g.finalize();

    let mut k_shared = [0u8; SS_BYTES];
    let mut r_seed = [0u8; 32];
    k_shared.copy_from_slice(&kr[0..32]);
    r_seed.copy_from_slice(&kr[32..64]);

    let ct = kpke_encrypt(ek, m, &r_seed);
    Ok((ct, k_shared))
}

/// FIPS 203 Algorithm 18 (`ML-KEM.Decaps_internal`): constant-time decapsulation with implicit rejection.
pub fn decaps_internal(dk: &[u8; DK_BYTES], ct: &[u8; CT_BYTES]) -> [u8; SS_BYTES] {
    let dk_pke = &dk[0..POLYVEC_BYTES];
    let mut ek = [0u8; EK_BYTES];
    ek.copy_from_slice(&dk[POLYVEC_BYTES..POLYVEC_BYTES + EK_BYTES]);
    let h = &dk[POLYVEC_BYTES + EK_BYTES..POLYVEC_BYTES + EK_BYTES + 32];
    let z = &dk[POLYVEC_BYTES + EK_BYTES + 32..DK_BYTES];

    let m_prime = kpke_decrypt(dk_pke, ct);

    let mut g = Sha3_512::new();
    g.absorb(&m_prime);
    g.absorb(h);
    let kr = g.finalize();

    let mut k_prime = [0u8; SS_BYTES];
    let mut r_prime = [0u8; 32];
    k_prime.copy_from_slice(&kr[0..32]);
    r_prime.copy_from_slice(&kr[32..64]);

    // Implicit-rejection secret K_bar = J(z || ct) = SHAKE256(z || ct, 32)
    let mut k_bar = [0u8; SS_BYTES];
    {
        let mut xof = Shake256::new();
        xof.absorb(z);
        xof.absorb(ct);
        xof.finalize();
        xof.squeeze(&mut k_bar);
    }

    let ct_prime = kpke_encrypt(&ek, &m_prime, &r_prime);

    // Constant-time equality mask: 0xFF if ct != ct_prime, 0x00 if equal
    let mut diff = 0u8;
    for i in 0..CT_BYTES {
        diff |= ct[i] ^ ct_prime[i];
    }
    let fail_mask = ((diff as i16 | -(diff as i16)) >> 8) as u8;

    let mut out = [0u8; SS_BYTES];
    for i in 0..SS_BYTES {
        out[i] = k_prime[i] ^ (fail_mask & (k_prime[i] ^ k_bar[i]));
    }
    out
}

/// Validated FIPS 203 ML-KEM-768 Decapsulation (checks `decapsulation_key_check` first).
pub fn decaps(dk: &[u8; DK_BYTES], ct: &[u8; CT_BYTES]) -> Result<[u8; SS_BYTES], &'static str> {
    if !decapsulation_key_check(dk) {
        return Err("FIPS 203 decapsulation key hash check failed");
    }
    Ok(decaps_internal(dk, ct))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn mlkem768_zetas_and_sizes() {
        assert_eq!(EK_BYTES, 1184);
        assert_eq!(DK_BYTES, 2400);
        assert_eq!(CT_BYTES, 1088);
        assert_eq!(SS_BYTES, 32);
        assert_eq!(ZETAS[0], -1044);
        assert_eq!(ZETAS[1], -758);
        assert_eq!(ZETAS[2], -359);
        assert_eq!(ZETAS[3], -1517);
        assert_eq!(ZETAS[127], 1628);
    }

    #[test]
    fn mlkem768_ntt_intt_roundtrip_and_avx2_bit_exact_parity() {
        let mut st: u64 = 0xCAFE_BABE_1234_5678;
        for _ in 0..64 {
            let mut orig = [0i16; N];
            for c in orig.iter_mut() {
                st = st.wrapping_mul(6364136223846793005).wrapping_add(1);
                *c = (((st >> 33) % (Q as u64)) as i16) - (Q / 2);
            }

            let mut a_scalar = orig;
            ntt_scalar(&mut a_scalar);

            #[cfg(target_arch = "x86_64")]
            if is_x86_feature_detected!("avx2") {
                let mut a_avx2 = orig;
                unsafe { ntt_avx2(&mut a_avx2) };
                assert_eq!(a_scalar, a_avx2, "ML-KEM-768 forward NTT AVX2 mismatch");

                let mut inv_scalar = a_scalar;
                let mut inv_avx2 = a_avx2;
                intt_scalar(&mut inv_scalar);
                unsafe { intt_avx2(&mut inv_avx2) };
                assert_eq!(inv_scalar, inv_avx2, "ML-KEM-768 inverse NTT AVX2 mismatch");
            }

            let mut back = a_scalar;
            intt_scalar(&mut back);
            for i in 0..N {
                assert_eq!(csubq_freeze(back[i]), csubq_freeze(orig[i]));
            }
        }
    }

    #[test]
    fn mlkem768_roundtrip_and_implicit_rejection() {
        let d = [0x11u8; 32];
        let z = [0x22u8; 32];
        let m = [0x33u8; 32];
        let (ek, dk) = keygen_internal(&d, &z);
        assert!(encapsulation_key_check(&ek));
        assert!(decapsulation_key_check(&dk));

        let (ct, ss_enc) = encaps_internal(&ek, &m).unwrap();
        let ss_dec = decaps(&dk, &ct).unwrap();
        assert_eq!(ss_enc, ss_dec);

        // Flip 1 bit in ciphertext -> implicit rejection must return deterministic K_bar != ss_enc
        let mut ct_bad = ct;
        ct_bad[42] ^= 0x01;
        let ss_rej = decaps(&dk, &ct_bad).unwrap();
        assert_ne!(ss_rej, ss_enc);
    }
}
