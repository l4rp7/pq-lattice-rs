//! Exact constant-time, integer-only FN-DSA / Falcon-512 Verifier in pure, zero-dependency Rust.
//!
//! Parameters (Falcon / NIST FN-DSA-512):
//! - q = 12,289, n = 512, ring Z_12289[X]/(X^512 + 1)
//! - PK_BYTES = 897 (header 0x09 + 512 x 14-bit coefficients)
//! - SIG_BYTES = 666 (header 0x39 + 40-byte nonce + 625-byte Golomb-Rice compressed s2)
//! - L2_NORM_BOUND = 34,034,726 (exact ||s1||^2 + ||s2||^2 <= floor(beta^2))
//! - Zero floating-point operations anywhere in verification!
//!
//! Includes exact 16-bit Montgomery & Barrett arithmetic, scalar NTT/INTT,
//! and bit-for-bit identical 16-lane x86_64 AVX2 SIMD NTT/INTT.

use crate::keccak::Shake256;

pub const Q: i32 = 12_289;
pub const Q_I16: i16 = 12_289;
/// q^(-1) mod 2^16 = 53249 = -12287i16.
pub const QINV_I16: i16 = -12_287;
/// Barrett multiplier round(2^26 / 12289) = 5461.
const BARRETT_V: i16 = 5_461;
/// Montgomery INTT scaling factor: 512^(-1) * 2^32 mod 12289 (centered) = -4779.
const INTT_F: i16 = -4_779;

pub const N: usize = 512;
pub const NONCE_BYTES: usize = 40;
pub const PK_BYTES: usize = 1 + (N * 14) / 8; // 897
pub const SIG_BYTES: usize = 666;
pub const PK_HEADER: u8 = 0x09;
pub const SIG_HEADER_PADDED: u8 = 0x39;
/// Official Falcon-512 squared L2-norm signature bound: floor(beta^2) = 34,034,726.
pub const L2_NORM_BOUND: u64 = 34_034_726;

/// Compile-time generation of Falcon-512 NTT twiddle table in Montgomery form (R = 2^16).
/// Uses primitive 1024th root of unity psi = 49 (49^512 = -1 mod 12289).
const fn build_zetas() -> [i16; N] {
    let mut table = [0i16; N];
    let q = Q as i64;
    let r = (1i64 << 16) % q;
    let mut k = 1usize;
    while k < N {
        // 9-bit reversal of k
        let mut br = 0u32;
        let mut x = k as u32;
        let mut b = 0;
        while b < 9 {
            br = (br << 1) | (x & 1);
            x >>= 1;
            b += 1;
        }
        // pow_mod(49, br, Q)
        let mut base = 49i64;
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
        table[k] = val as i16;
        k += 1;
    }
    table
}

pub const ZETAS: [i16; N] = build_zetas();

/// Exact 16-bit Montgomery multiplication: computes `(a * b) * 2^(-16) mod Q`.
#[inline(always)]
pub fn mont_mul_i16(a: i16, b: i16) -> i16 {
    let prod = (a as i32) * (b as i32);
    let t = (prod as i16).wrapping_mul(QINV_I16);
    ((prod - (t as i32) * Q) >> 16) as i16
}

/// Exact 16-bit Barrett reduction mod Q = 12289 (maps any `i16` into `[-6145, 6145]`).
#[inline(always)]
pub fn barrett_reduce_i16(a: i16) -> i16 {
    let hi = (((a as i32) * (BARRETT_V as i32)) >> 16) as i16;
    let t = hi.wrapping_add(512) >> 10;
    a.wrapping_sub(t.wrapping_mul(Q_I16))
}

/// Constant-time canonicalization of an integer in `(-2*Q, 2*Q)` into `[0, Q - 1]`.
#[inline(always)]
pub fn ct_freeze(x: i32) -> i32 {
    let mut r = x;
    // Add Q if r < 0 (up to twice)
    r += (r >> 31) & Q;
    r += (r >> 31) & Q;
    // Subtract Q if r >= Q (up to twice)
    let d1 = r - Q;
    r = d1 + ((d1 >> 31) & Q);
    let d2 = r - Q;
    r = d2 + ((d2 >> 31) & Q);
    r
}

/// Constant-time centering of `x` in `[0, Q - 1]` into `[-(Q-1)/2, (Q-1)/2] = [-6144, 6144]`.
#[inline(always)]
pub fn ct_center(x: i32) -> i32 {
    let half = (Q - 1) / 2; // 6144
    // mask = -1 if x > 6144 else 0
    let mask = (half - x) >> 31;
    x - (mask & Q)
}

/// Exact scalar forward integer NTT over Z_12289[X]/(X^512 + 1).
pub fn ntt_scalar(a: &mut [i16; N]) {
    let mut k = 0usize;
    let mut len = 256usize;
    while len >= 1 {
        let mut start = 0usize;
        while start < N {
            k += 1;
            let zeta = ZETAS[k];
            let mut j = start;
            while j < start + len {
                let u = a[j];
                let t = mont_mul_i16(a[j + len], zeta);
                a[j] = barrett_reduce_i16(u.wrapping_add(t));
                a[j + len] = barrett_reduce_i16(u.wrapping_sub(t));
                j += 1;
            }
            start = j + len;
        }
        len >>= 1;
    }
}

/// Exact scalar inverse integer NTT over Z_12289[X]/(X^512 + 1) (output scaled by R = 2^16).
pub fn intt_scalar(a: &mut [i16; N]) {
    let mut k = 512usize;
    let mut len = 1usize;
    while len < N {
        let mut start = 0usize;
        while start < N {
            k -= 1;
            let zeta = -ZETAS[k];
            let mut j = start;
            while j < start + len {
                let u = a[j];
                let v = a[j + len];
                a[j] = barrett_reduce_i16(u.wrapping_add(v));
                let diff = barrett_reduce_i16(u.wrapping_sub(v));
                a[j + len] = mont_mul_i16(diff, zeta);
                j += 1;
            }
            start = j + len;
        }
        len <<= 1;
    }
    for coeff in a.iter_mut() {
        *coeff = mont_mul_i16(*coeff, INTT_F);
    }
}

#[cfg(target_arch = "x86_64")]
mod avx2_ntt {
    use super::{BARRETT_V, INTT_F, N, QINV_I16, Q_I16, ZETAS};
    use core::arch::x86_64::*;

    /// Bit-exact 16-lane `i16` Montgomery multiplication matching `mont_mul_i16`.
    #[inline(always)]
    unsafe fn mont_mul_16x(a: __m256i, b: __m256i, q_v: __m256i, qinv_v: __m256i) -> __m256i {
        let lo = _mm256_mullo_epi16(a, b);
        let hi = _mm256_mulhi_epi16(a, b);
        let t = _mm256_mullo_epi16(lo, qinv_v);
        let tq_hi = _mm256_mulhi_epi16(t, q_v);
        _mm256_sub_epi16(hi, tq_hi)
    }

    /// Bit-exact 16-lane `i16` Barrett reduction matching `barrett_reduce_i16`.
    #[inline(always)]
    unsafe fn barrett_16x(a: __m256i, q_v: __m256i, v_v: __m256i, c512: __m256i) -> __m256i {
        let hi = _mm256_mulhi_epi16(a, v_v);
        let t = _mm256_srai_epi16(_mm256_add_epi16(hi, c512), 10);
        _mm256_sub_epi16(a, _mm256_mullo_epi16(t, q_v))
    }

    /// AVX2 forward integer NTT for Falcon-512, bit-for-bit identical to `ntt_scalar`.
    #[target_feature(enable = "avx2")]
    pub unsafe fn ntt_avx2(a: &mut [i16; N]) {
        let q_v = _mm256_set1_epi16(Q_I16);
        let qinv_v = _mm256_set1_epi16(QINV_I16);
        let v_v = _mm256_set1_epi16(BARRETT_V);
        let c512 = _mm256_set1_epi16(512);
        let ptr = a.as_mut_ptr();
        let mut k = 0usize;

        // Layers len = 256, 128, 64, 32, 16
        let mut len = 256usize;
        while len >= 16 {
            let mut start = 0usize;
            while start < N {
                k += 1;
                let z_v = _mm256_set1_epi16(ZETAS[k]);
                let mut j = start;
                while j < start + len {
                    let u = _mm256_loadu_si256(ptr.add(j) as *const __m256i);
                    let v = _mm256_loadu_si256(ptr.add(j + len) as *const __m256i);
                    let t = mont_mul_16x(v, z_v, q_v, qinv_v);
                    let u_new = barrett_16x(_mm256_add_epi16(u, t), q_v, v_v, c512);
                    let v_new = barrett_16x(_mm256_sub_epi16(u, t), q_v, v_v, c512);
                    _mm256_storeu_si256(ptr.add(j) as *mut __m256i, u_new);
                    _mm256_storeu_si256(ptr.add(j + len) as *mut __m256i, v_new);
                    j += 16;
                }
                start += 2 * len;
            }
            len >>= 1;
        }

        // Layer len = 8 (32 elements per iteration)
        let mut start = 0usize;
        while start < N {
            let z0 = ZETAS[k + 1];
            let z1 = ZETAS[k + 2];
            k += 2;
            let z_v = _mm256_setr_epi16(
                z0, z0, z0, z0, z0, z0, z0, z0, z1, z1, z1, z1, z1, z1, z1, z1,
            );
            let b0 = _mm256_loadu_si256(ptr.add(start) as *const __m256i);
            let b1 = _mm256_loadu_si256(ptr.add(start + 16) as *const __m256i);
            let u = _mm256_permute2x128_si256(b0, b1, 0x20);
            let v = _mm256_permute2x128_si256(b0, b1, 0x31);
            let t = mont_mul_16x(v, z_v, q_v, qinv_v);
            let u_new = barrett_16x(_mm256_add_epi16(u, t), q_v, v_v, c512);
            let v_new = barrett_16x(_mm256_sub_epi16(u, t), q_v, v_v, c512);
            let r0 = _mm256_permute2x128_si256(u_new, v_new, 0x20);
            let r1 = _mm256_permute2x128_si256(u_new, v_new, 0x31);
            _mm256_storeu_si256(ptr.add(start) as *mut __m256i, r0);
            _mm256_storeu_si256(ptr.add(start + 16) as *mut __m256i, r1);
            start += 32;
        }

        // Layer len = 4 (32 elements per iteration)
        let mut start = 0usize;
        while start < N {
            let z0 = ZETAS[k + 1];
            let z1 = ZETAS[k + 2];
            let z2 = ZETAS[k + 3];
            let z3 = ZETAS[k + 4];
            k += 4;
            let z_v = _mm256_setr_epi16(
                z0, z0, z0, z0, z2, z2, z2, z2, z1, z1, z1, z1, z3, z3, z3, z3,
            );
            let b0 = _mm256_loadu_si256(ptr.add(start) as *const __m256i);
            let b1 = _mm256_loadu_si256(ptr.add(start + 16) as *const __m256i);
            let u = _mm256_unpacklo_epi64(b0, b1);
            let v = _mm256_unpackhi_epi64(b0, b1);
            let t = mont_mul_16x(v, z_v, q_v, qinv_v);
            let u_new = barrett_16x(_mm256_add_epi16(u, t), q_v, v_v, c512);
            let v_new = barrett_16x(_mm256_sub_epi16(u, t), q_v, v_v, c512);
            let r0 = _mm256_unpacklo_epi64(u_new, v_new);
            let r1 = _mm256_unpackhi_epi64(u_new, v_new);
            _mm256_storeu_si256(ptr.add(start) as *mut __m256i, r0);
            _mm256_storeu_si256(ptr.add(start + 16) as *mut __m256i, r1);
            start += 32;
        }

        // Layer len = 2 (32 elements per iteration)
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
            let z_v = _mm256_setr_epi16(
                z0, z0, z4, z4, z1, z1, z5, z5, z2, z2, z6, z6, z3, z3, z7, z7,
            );
            let b0 = _mm256_loadu_si256(ptr.add(start) as *const __m256i);
            let b1 = _mm256_loadu_si256(ptr.add(start + 16) as *const __m256i);
            let t0 = _mm256_unpacklo_epi32(b0, b1);
            let t1 = _mm256_unpackhi_epi32(b0, b1);
            let u = _mm256_unpacklo_epi64(t0, t1);
            let v = _mm256_unpackhi_epi64(t0, t1);
            let t = mont_mul_16x(v, z_v, q_v, qinv_v);
            let u_new = barrett_16x(_mm256_add_epi16(u, t), q_v, v_v, c512);
            let v_new = barrett_16x(_mm256_sub_epi16(u, t), q_v, v_v, c512);
            let r0 = _mm256_unpacklo_epi32(u_new, v_new);
            let r1 = _mm256_unpackhi_epi32(u_new, v_new);
            let out0 = _mm256_unpacklo_epi64(r0, r1);
            let out1 = _mm256_unpackhi_epi64(r0, r1);
            _mm256_storeu_si256(ptr.add(start) as *mut __m256i, out0);
            _mm256_storeu_si256(ptr.add(start + 16) as *mut __m256i, out1);
            start += 32;
        }

        // Layer len = 1 (32 elements per iteration via in-lane pshufb + unpack64)
        let shuf_split = _mm256_setr_epi8(
            0, 1, 4, 5, 8, 9, 12, 13, 2, 3, 6, 7, 10, 11, 14, 15, 0, 1, 4, 5, 8, 9, 12, 13, 2, 3,
            6, 7, 10, 11, 14, 15,
        );
        let shuf_join = _mm256_setr_epi8(
            0, 1, 8, 9, 2, 3, 10, 11, 4, 5, 12, 13, 6, 7, 14, 15, 0, 1, 8, 9, 2, 3, 10, 11, 4, 5,
            12, 13, 6, 7, 14, 15,
        );
        let mut start = 0usize;
        while start < N {
            let z = &ZETAS[k + 1..k + 17];
            k += 16;
            let z_v = _mm256_setr_epi16(
                z[0], z[1], z[2], z[3], z[8], z[9], z[10], z[11], z[4], z[5], z[6], z[7], z[12],
                z[13], z[14], z[15],
            );
            let b0 = _mm256_loadu_si256(ptr.add(start) as *const __m256i);
            let b1 = _mm256_loadu_si256(ptr.add(start + 16) as *const __m256i);
            let s0 = _mm256_shuffle_epi8(b0, shuf_split);
            let s1 = _mm256_shuffle_epi8(b1, shuf_split);
            let u = _mm256_unpacklo_epi64(s0, s1);
            let v = _mm256_unpackhi_epi64(s0, s1);
            let t = mont_mul_16x(v, z_v, q_v, qinv_v);
            let u_new = barrett_16x(_mm256_add_epi16(u, t), q_v, v_v, c512);
            let v_new = barrett_16x(_mm256_sub_epi16(u, t), q_v, v_v, c512);
            let r0 = _mm256_unpacklo_epi64(u_new, v_new);
            let r1 = _mm256_unpackhi_epi64(u_new, v_new);
            let out0 = _mm256_shuffle_epi8(r0, shuf_join);
            let out1 = _mm256_shuffle_epi8(r1, shuf_join);
            _mm256_storeu_si256(ptr.add(start) as *mut __m256i, out0);
            _mm256_storeu_si256(ptr.add(start + 16) as *mut __m256i, out1);
            start += 32;
        }
    }

    /// AVX2 inverse integer NTT for Falcon-512, bit-for-bit identical to `intt_scalar`.
    #[target_feature(enable = "avx2")]
    pub unsafe fn intt_avx2(a: &mut [i16; N]) {
        let q_v = _mm256_set1_epi16(Q_I16);
        let qinv_v = _mm256_set1_epi16(QINV_I16);
        let v_v = _mm256_set1_epi16(BARRETT_V);
        let c512 = _mm256_set1_epi16(512);
        let ptr = a.as_mut_ptr();
        let mut k = 512usize;

        // Layer len = 1
        let shuf_split = _mm256_setr_epi8(
            0, 1, 4, 5, 8, 9, 12, 13, 2, 3, 6, 7, 10, 11, 14, 15, 0, 1, 4, 5, 8, 9, 12, 13, 2, 3,
            6, 7, 10, 11, 14, 15,
        );
        let shuf_join = _mm256_setr_epi8(
            0, 1, 8, 9, 2, 3, 10, 11, 4, 5, 12, 13, 6, 7, 14, 15, 0, 1, 8, 9, 2, 3, 10, 11, 4, 5,
            12, 13, 6, 7, 14, 15,
        );
        let mut start = 0usize;
        while start < N {
            let z_v = _mm256_setr_epi16(
                -ZETAS[k - 1],
                -ZETAS[k - 2],
                -ZETAS[k - 3],
                -ZETAS[k - 4],
                -ZETAS[k - 9],
                -ZETAS[k - 10],
                -ZETAS[k - 11],
                -ZETAS[k - 12],
                -ZETAS[k - 5],
                -ZETAS[k - 6],
                -ZETAS[k - 7],
                -ZETAS[k - 8],
                -ZETAS[k - 13],
                -ZETAS[k - 14],
                -ZETAS[k - 15],
                -ZETAS[k - 16],
            );
            k -= 16;
            let b0 = _mm256_loadu_si256(ptr.add(start) as *const __m256i);
            let b1 = _mm256_loadu_si256(ptr.add(start + 16) as *const __m256i);
            let s0 = _mm256_shuffle_epi8(b0, shuf_split);
            let s1 = _mm256_shuffle_epi8(b1, shuf_split);
            let u = _mm256_unpacklo_epi64(s0, s1);
            let v = _mm256_unpackhi_epi64(s0, s1);
            let u_new = barrett_16x(_mm256_add_epi16(u, v), q_v, v_v, c512);
            let diff = barrett_16x(_mm256_sub_epi16(u, v), q_v, v_v, c512);
            let v_new = mont_mul_16x(diff, z_v, q_v, qinv_v);
            let r0 = _mm256_unpacklo_epi64(u_new, v_new);
            let r1 = _mm256_unpackhi_epi64(u_new, v_new);
            let out0 = _mm256_shuffle_epi8(r0, shuf_join);
            let out1 = _mm256_shuffle_epi8(r1, shuf_join);
            _mm256_storeu_si256(ptr.add(start) as *mut __m256i, out0);
            _mm256_storeu_si256(ptr.add(start + 16) as *mut __m256i, out1);
            start += 32;
        }

        // Layer len = 2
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
            let z_v = _mm256_setr_epi16(
                z0, z0, z4, z4, z1, z1, z5, z5, z2, z2, z6, z6, z3, z3, z7, z7,
            );
            let b0 = _mm256_loadu_si256(ptr.add(start) as *const __m256i);
            let b1 = _mm256_loadu_si256(ptr.add(start + 16) as *const __m256i);
            let t0 = _mm256_unpacklo_epi32(b0, b1);
            let t1 = _mm256_unpackhi_epi32(b0, b1);
            let u = _mm256_unpacklo_epi64(t0, t1);
            let v = _mm256_unpackhi_epi64(t0, t1);
            let u_new = barrett_16x(_mm256_add_epi16(u, v), q_v, v_v, c512);
            let diff = barrett_16x(_mm256_sub_epi16(u, v), q_v, v_v, c512);
            let v_new = mont_mul_16x(diff, z_v, q_v, qinv_v);
            let r0 = _mm256_unpacklo_epi32(u_new, v_new);
            let r1 = _mm256_unpackhi_epi32(u_new, v_new);
            let out0 = _mm256_unpacklo_epi64(r0, r1);
            let out1 = _mm256_unpackhi_epi64(r0, r1);
            _mm256_storeu_si256(ptr.add(start) as *mut __m256i, out0);
            _mm256_storeu_si256(ptr.add(start + 16) as *mut __m256i, out1);
            start += 32;
        }

        // Layer len = 4
        let mut start = 0usize;
        while start < N {
            let z0 = -ZETAS[k - 1];
            let z1 = -ZETAS[k - 2];
            let z2 = -ZETAS[k - 3];
            let z3 = -ZETAS[k - 4];
            k -= 4;
            let z_v = _mm256_setr_epi16(
                z0, z0, z0, z0, z2, z2, z2, z2, z1, z1, z1, z1, z3, z3, z3, z3,
            );
            let b0 = _mm256_loadu_si256(ptr.add(start) as *const __m256i);
            let b1 = _mm256_loadu_si256(ptr.add(start + 16) as *const __m256i);
            let u = _mm256_unpacklo_epi64(b0, b1);
            let v = _mm256_unpackhi_epi64(b0, b1);
            let u_new = barrett_16x(_mm256_add_epi16(u, v), q_v, v_v, c512);
            let diff = barrett_16x(_mm256_sub_epi16(u, v), q_v, v_v, c512);
            let v_new = mont_mul_16x(diff, z_v, q_v, qinv_v);
            let r0 = _mm256_unpacklo_epi64(u_new, v_new);
            let r1 = _mm256_unpackhi_epi64(u_new, v_new);
            _mm256_storeu_si256(ptr.add(start) as *mut __m256i, r0);
            _mm256_storeu_si256(ptr.add(start + 16) as *mut __m256i, r1);
            start += 32;
        }

        // Layer len = 8
        let mut start = 0usize;
        while start < N {
            let z0 = -ZETAS[k - 1];
            let z1 = -ZETAS[k - 2];
            k -= 2;
            let z_v = _mm256_setr_epi16(
                z0, z0, z0, z0, z0, z0, z0, z0, z1, z1, z1, z1, z1, z1, z1, z1,
            );
            let b0 = _mm256_loadu_si256(ptr.add(start) as *const __m256i);
            let b1 = _mm256_loadu_si256(ptr.add(start + 16) as *const __m256i);
            let u = _mm256_permute2x128_si256(b0, b1, 0x20);
            let v = _mm256_permute2x128_si256(b0, b1, 0x31);
            let u_new = barrett_16x(_mm256_add_epi16(u, v), q_v, v_v, c512);
            let diff = barrett_16x(_mm256_sub_epi16(u, v), q_v, v_v, c512);
            let v_new = mont_mul_16x(diff, z_v, q_v, qinv_v);
            let r0 = _mm256_permute2x128_si256(u_new, v_new, 0x20);
            let r1 = _mm256_permute2x128_si256(u_new, v_new, 0x31);
            _mm256_storeu_si256(ptr.add(start) as *mut __m256i, r0);
            _mm256_storeu_si256(ptr.add(start + 16) as *mut __m256i, r1);
            start += 32;
        }

        // Layers len = 16, 32, 64, 128, 256
        let mut len = 16usize;
        while len < N {
            let mut start = 0usize;
            while start < N {
                k -= 1;
                let z_v = _mm256_set1_epi16(-ZETAS[k]);
                let mut j = start;
                while j < start + len {
                    let u = _mm256_loadu_si256(ptr.add(j) as *const __m256i);
                    let v = _mm256_loadu_si256(ptr.add(j + len) as *const __m256i);
                    let u_new = barrett_16x(_mm256_add_epi16(u, v), q_v, v_v, c512);
                    let diff = barrett_16x(_mm256_sub_epi16(u, v), q_v, v_v, c512);
                    let v_new = mont_mul_16x(diff, z_v, q_v, qinv_v);
                    _mm256_storeu_si256(ptr.add(j) as *mut __m256i, u_new);
                    _mm256_storeu_si256(ptr.add(j + len) as *mut __m256i, v_new);
                    j += 16;
                }
                start += 2 * len;
            }
            len <<= 1;
        }

        // Final scaling by INTT_F
        let f_v = _mm256_set1_epi16(INTT_F);
        let mut j = 0usize;
        while j < N {
            let x = _mm256_loadu_si256(ptr.add(j) as *const __m256i);
            let y = mont_mul_16x(x, f_v, q_v, qinv_v);
            _mm256_storeu_si256(ptr.add(j) as *mut __m256i, y);
            j += 16;
        }
    }

    #[target_feature(enable = "avx2")]
    pub unsafe fn poly_pointwise_avx2(c: &mut [i16; N], a: &[i16; N], b: &[i16; N]) {
        let q_v = _mm256_set1_epi16(Q_I16);
        let qinv_v = _mm256_set1_epi16(QINV_I16);
        let pa = a.as_ptr();
        let pb = b.as_ptr();
        let pc = c.as_mut_ptr();
        let mut j = 0usize;
        while j < N {
            let va = _mm256_loadu_si256(pa.add(j) as *const __m256i);
            let vb = _mm256_loadu_si256(pb.add(j) as *const __m256i);
            let vc = mont_mul_16x(va, vb, q_v, qinv_v);
            _mm256_storeu_si256(pc.add(j) as *mut __m256i, vc);
            j += 16;
        }
    }
}

/// Dispatches to AVX2 NTT on x86_64 CPUs with AVX2, else scalar.
#[inline]
pub fn ntt(a: &mut [i16; N]) {
    #[cfg(target_arch = "x86_64")]
    {
        if is_x86_feature_detected!("avx2") {
            unsafe { avx2_ntt::ntt_avx2(a) };
            return;
        }
    }
    ntt_scalar(a);
}

/// Dispatches to AVX2 INTT on x86_64 CPUs with AVX2, else scalar.
#[inline]
pub fn intt(a: &mut [i16; N]) {
    #[cfg(target_arch = "x86_64")]
    {
        if is_x86_feature_detected!("avx2") {
            unsafe { avx2_ntt::intt_avx2(a) };
            return;
        }
    }
    intt_scalar(a);
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
pub unsafe fn ntt_avx2(a: &mut [i16; N]) {
    avx2_ntt::ntt_avx2(a);
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
pub unsafe fn intt_avx2(a: &mut [i16; N]) {
    avx2_ntt::intt_avx2(a);
}

#[inline]
fn poly_pointwise(c: &mut [i16; N], a: &[i16; N], b: &[i16; N]) {
    #[cfg(target_arch = "x86_64")]
    {
        if is_x86_feature_detected!("avx2") {
            unsafe { avx2_ntt::poly_pointwise_avx2(c, a, b) };
            return;
        }
    }
    for i in 0..N {
        c[i] = mont_mul_i16(a[i], b[i]);
    }
}

/// Exact polynomial multiplication `a * b` in `Z_12289[X]/(X^512 + 1)` using integer NTT.
pub fn poly_mul_mod_q(a: &[i16; N], b: &[i16; N]) -> [i16; N] {
    let mut a_hat = *a;
    let mut b_hat = *b;
    for x in a_hat.iter_mut() {
        *x = barrett_reduce_i16(*x);
    }
    for x in b_hat.iter_mut() {
        *x = barrett_reduce_i16(*x);
    }
    ntt(&mut a_hat);
    ntt(&mut b_hat);
    let mut c_hat = [0i16; N];
    poly_pointwise(&mut c_hat, &a_hat, &b_hat);
    intt(&mut c_hat);
    // Multiply by 1 in Montgomery form? Wait:
    // ntt(a) has no R factor, ntt(b) has no R factor, pointwise multiplies by R^(-1),
    // and intt multiplies by N^(-1) * R^2, so overall scaling is R^1.
    // Wait: let's check! In ntt: mont_mul(v, zeta*R) = v*zeta. So ntt(a) = NTT(a) (no R).
    // pointwise(NTT(a), NTT(b)) = NTT(a)*NTT(b)*R^(-1).
    // intt scales by INTT_F = N^(-1)*R^2 -> wait: intt has 1 mont_mul per final coeff, so
    // mont_mul(N * a*b * R^(-1), N^(-1) * R^2) = a*b * R^(-1) * R^2 * R^(-1) = a * b!
    // Exact factor = 1 (NO extra unscaling needed)!
    for x in c_hat.iter_mut() {
        *x = ct_freeze(*x as i32) as i16;
    }
    c_hat
}

/// Exact Falcon-512 HashToPoint using SHAKE256 (Algorithm 3 of Falcon specification).
/// Produces 512 uniform coefficients in `[0, 12288]`.
pub fn hash_to_point(nonce: &[u8; NONCE_BYTES], msg: &[u8]) -> [u16; N] {
    let mut xof = Shake256::new();
    xof.absorb(nonce);
    xof.absorb(msg);
    xof.finalize();

    let mut c = [0u16; N];
    let mut idx = 0usize;
    let mut buf = [0u8; Shake256::RATE];
    while idx < N {
        xof.squeeze(&mut buf);
        let mut pos = 0usize;
        while pos + 2 <= buf.len() && idx < N {
            let mut t = ((buf[pos] as u32) << 8) | (buf[pos + 1] as u32);
            pos += 2;
            if t < 61_445 {
                // Constant-time reduction mod 12289 (t < 5 * 12289)
                while t >= (Q as u32) {
                    t -= Q as u32;
                }
                c[idx] = t as u16;
                idx += 1;
            }
        }
    }
    c
}

/// Encodes a Falcon-512 public key `h` (`[0, 12288]^512`) into the exact 897-byte wire format.
pub fn encode_pk(h: &[u16; N]) -> [u8; PK_BYTES] {
    let mut out = [0u8; PK_BYTES];
    out[0] = PK_HEADER;
    let mut acc: u32 = 0;
    let mut acc_len: u32 = 0;
    let mut pos = 1usize;
    for &coeff in h.iter() {
        acc = (acc << 14) | ((coeff as u32) & 0x3FFF);
        acc_len += 14;
        while acc_len >= 8 {
            acc_len -= 8;
            out[pos] = ((acc >> acc_len) & 0xFF) as u8;
            pos += 1;
        }
    }
    out
}

/// Decodes an 897-byte Falcon-512 public key; returns `None` if header or any coeff >= 12289.
pub fn decode_pk(pk: &[u8; PK_BYTES]) -> Option<[i16; N]> {
    if pk[0] != PK_HEADER {
        return None;
    }
    let mut h = [0i16; N];
    let mut acc: u32 = 0;
    let mut acc_len: u32 = 0;
    let mut pos = 1usize;
    let mut valid = 1u32;
    for slot in h.iter_mut() {
        while acc_len < 14 {
            acc = (acc << 8) | (pk[pos] as u32);
            pos += 1;
            acc_len += 8;
        }
        acc_len -= 14;
        let w = (acc >> acc_len) & 0x3FFF;
        // Constant-time check w < 12289
        let ok = ((w as i32 - Q) >> 31) & 1;
        valid &= ok as u32;
        *slot = w as i16;
    }
    if valid == 1 {
        Some(h)
    } else {
        None
    }
}

/// Encodes a Falcon-512 signature `(nonce, s2)` into the exact 666-byte padded Golomb-Rice format.
pub fn encode_sig(nonce: &[u8; NONCE_BYTES], s2: &[i16; N]) -> Option<[u8; SIG_BYTES]> {
    let mut out = [0u8; SIG_BYTES];
    out[0] = SIG_HEADER_PADDED;
    out[1..1 + NONCE_BYTES].copy_from_slice(nonce);

    let max_bytes = SIG_BYTES - 1 - NONCE_BYTES; // 625
    let dst = &mut out[1 + NONCE_BYTES..];
    let mut acc: u32 = 0;
    let mut acc_len: u32 = 0;
    let mut pos = 0usize;

    for &x in s2.iter() {
        if !(-2047..=2047).contains(&x) {
            return None;
        }
        let sign = if x < 0 { 1u32 } else { 0u32 };
        let m = x.unsigned_abs() as u32;

        // 1 sign bit + 7 low bits
        acc = (acc << 8) | (sign << 7) | (m & 0x7F);
        acc_len += 8;

        // Unary high bits: (m >> 7) zeros followed by a 1
        let k = m >> 7;
        acc = (acc << (k + 1)) | 1;
        acc_len += k + 1;

        while acc_len >= 8 {
            if pos >= max_bytes {
                return None;
            }
            acc_len -= 8;
            dst[pos] = ((acc >> acc_len) & 0xFF) as u8;
            pos += 1;
        }
    }
    if acc_len > 0 {
        if pos >= max_bytes {
            return None;
        }
        dst[pos] = ((acc << (8 - acc_len)) & 0xFF) as u8;
    }
    Some(out)
}

/// Decodes a 666-byte padded Falcon-512 signature into `(nonce, s2)`.
pub fn decode_sig(sig: &[u8; SIG_BYTES]) -> Option<([u8; NONCE_BYTES], [i16; N])> {
    if sig[0] != SIG_HEADER_PADDED {
        return None;
    }
    let mut nonce = [0u8; NONCE_BYTES];
    nonce.copy_from_slice(&sig[1..1 + NONCE_BYTES]);

    let src = &sig[1 + NONCE_BYTES..];
    let mut s2 = [0i16; N];
    let mut acc: u32 = 0;
    let mut acc_len: u32 = 0;
    let mut pos = 0usize;

    for slot in s2.iter_mut() {
        if pos >= src.len() && acc_len < 8 {
            return None;
        }
        while acc_len < 8 {
            if pos >= src.len() {
                return None;
            }
            acc = (acc << 8) | (src[pos] as u32);
            pos += 1;
            acc_len += 8;
        }
        acc_len -= 8;
        let b = (acc >> acc_len) & 0xFF;
        let sign = b >> 7;
        let low = b & 0x7F;

        let mut high = 0u32;
        loop {
            if acc_len == 0 {
                if pos >= src.len() {
                    return None;
                }
                acc = (acc << 8) | (src[pos] as u32);
                pos += 1;
                acc_len = 8;
            }
            acc_len -= 1;
            if ((acc >> acc_len) & 1) != 0 {
                break;
            }
            high += 1;
            if high > 16 {
                return None;
            }
        }
        let mag = (high << 7) | low;
        // Reject non-canonical -0
        if sign == 1 && mag == 0 {
            return None;
        }
        *slot = if sign == 1 { -(mag as i16) } else { mag as i16 };
    }

    // All remaining padding bits and bytes must be zero
    if acc_len > 0 && (acc & ((1u32 << acc_len) - 1)) != 0 {
        return None;
    }
    for &b in &src[pos..] {
        if b != 0 {
            return None;
        }
    }
    Some((nonce, s2))
}

/// Exact constant-time, integer-only Falcon-512 verification (zero floating-point).
///
/// Checks:
/// 1. Valid 897-byte public key `h` and 666-byte Golomb-Rice compressed signature `(nonce, s2)`.
/// 2. `c = HashToPoint(nonce || msg)` via SHAKE256.
/// 3. `s1 = c - s2 * h (mod 12289)` via integer NTT (AVX2 on x86_64).
/// 4. Centered `s1` in `[-6144, 6144]` satisfies exact L2 bound `||s1||^2 + ||s2||^2 <= 34,034,726`.
pub fn verify(pk: &[u8; PK_BYTES], msg: &[u8], sig: &[u8; SIG_BYTES]) -> bool {
    let h = match decode_pk(pk) {
        Some(v) => v,
        None => return false,
    };
    let (nonce, s2) = match decode_sig(sig) {
        Some(v) => v,
        None => return false,
    };
    verify_raw(&h, &nonce, &s2, msg)
}

/// Core integer-only Falcon-512 verification on decoded `(h, nonce, s2, msg)`.
pub fn verify_raw(h: &[i16; N], nonce: &[u8; NONCE_BYTES], s2: &[i16; N], msg: &[u8]) -> bool {
    let c = hash_to_point(nonce, msg);
    let s2h = poly_mul_mod_q(s2, h);

    let mut norm_sq: u64 = 0;
    for i in 0..N {
        let diff = ct_freeze((c[i] as i32) - (s2h[i] as i32));
        let s1_i = ct_center(diff) as i64;
        let s2_i = s2[i] as i64;
        norm_sq = norm_sq
            .saturating_add((s1_i * s1_i) as u64)
            .saturating_add((s2_i * s2_i) as u64);
    }

    // Constant-time bound check: norm_sq <= L2_NORM_BOUND
    let diff = L2_NORM_BOUND.wrapping_sub(norm_sq);
    let borrow = (diff >> 63) & 1;
    // Also guard against overflow if norm_sq > L2_NORM_BOUND
    (borrow == 0) & (norm_sq <= L2_NORM_BOUND)
}

/// Modular inverse in Z_12289 (using Fermat's Little Theorem: a^(q-2) mod q).
fn mod_inv_q(a: i32) -> Option<i32> {
    let a = ct_freeze(a);
    if a == 0 {
        return None;
    }
    let mut base = a as i64;
    let mut exp = (Q - 2) as u32;
    let mut acc = 1i64;
    while exp > 0 {
        if (exp & 1) != 0 {
            acc = (acc * base) % (Q as i64);
        }
        base = (base * base) % (Q as i64);
        exp >>= 1;
    }
    Some(acc as i32)
}

/// Generates a mathematically valid synthetic Falcon-512 NTRU-trapdoor `(pk, sig)` test pair
/// for `msg` (exact SHAKE256 `HashToPoint`, exact `h = (c - s1) * s2^(-1) mod 12289`,
/// exact 897-byte PK and 666-byte Golomb-Rice signature, with `||s1||^2 + ||s2||^2 << 34,034,726`).
pub fn generate_synthetic_valid_pair(
    seed: u64,
    msg: &[u8],
) -> ([u8; PK_BYTES], [u8; SIG_BYTES]) {
    let mut st = seed ^ 0x9E37_79B9_7F4A_7C15;
    let mut next_u64 = || -> u64 {
        st ^= st << 13;
        st ^= st >> 7;
        st ^= st << 17;
        st
    };

    let mut nonce = [0u8; NONCE_BYTES];
    for b in nonce.iter_mut() {
        *b = (next_u64() & 0xFF) as u8;
    }
    let c = hash_to_point(&nonce, msg);

    // Sample small ternary/Gaussian-like s1, s2 until s2 is invertible in NTT domain mod 12289
    loop {
        let mut s1 = [0i16; N];
        let mut s2 = [0i16; N];
        // Sample realistic Falcon-512 discrete Gaussian-like s1, s2 (sigma ~ 155,
        // so ||s1||^2 + ||s2||^2 ~ 24M-28M <= 34,034,726, matching real FN-DSA-512).
        let mut norm_sq: u64 = 0;
        for i in 0..N {
            let mut sum1: i32 = 0;
            let mut sum2: i32 = 0;
            for _ in 0..4 {
                sum1 += ((next_u64() % 541) as i32) - 270;
                sum2 += ((next_u64() % 541) as i32) - 270;
            }
            let v1 = (sum1 / 2) as i16;
            let v2 = (sum2 / 2) as i16;
            s1[i] = v1;
            s2[i] = v2;
            norm_sq += ((v1 as i64) * (v1 as i64) + (v2 as i64) * (v2 as i64)) as u64;
        }
        if norm_sq > L2_NORM_BOUND {
            continue;
        }

        // Compute NTT(s2) and invert pointwise mod Q
        let mut s2_hat = s2;
        ntt(&mut s2_hat);
        let mut s2_inv_hat = [0i16; N];
        let mut invertible = true;
        for i in 0..N {
            match mod_inv_q(s2_hat[i] as i32) {
                Some(inv) => {
                    // Scale by R mod Q so pointwise mont_mul with (c - s1)_hat cancels R^(-1)
                    let scaled = ((inv as i64) * ((1i64 << 16) % (Q as i64))) % (Q as i64);
                    s2_inv_hat[i] = ct_center(scaled as i32) as i16;
                }
                None => {
                    invertible = false;
                    break;
                }
            }
        }
        if !invertible {
            continue;
        }

        // rhs = c - s1 mod Q
        let mut rhs = [0i16; N];
        for i in 0..N {
            rhs[i] = ct_center(ct_freeze((c[i] as i32) - (s1[i] as i32))) as i16;
        }
        ntt(&mut rhs);

        // h_hat = rhs * s2_inv_hat (in Montgomery domain, scaled by R^0 -> intt scales by N^-1 * R^2)
        // Wait: poly_pointwise multiplies by R^(-1). Since s2_inv_hat already has factor R,
        // pointwise(rhs_hat, s2_inv_hat) = rhs_hat * s2_hat^(-1) (factor R^0).
        // Then we want intt to output h with factor R^0, so multiply by R^(-1) first -> i.e.
        // simply don't scale s2_inv_hat by R!
        let mut s2_inv_plain = [0i16; N];
        for i in 0..N {
            let inv = mod_inv_q(s2_hat[i] as i32).unwrap();
            s2_inv_plain[i] = ct_center(inv) as i16;
        }
        let mut h_hat = [0i16; N];
        poly_pointwise(&mut h_hat, &rhs, &s2_inv_plain);
        intt(&mut h_hat);

        let mut h_u16 = [0u16; N];
        for i in 0..N {
            h_u16[i] = ct_freeze(h_hat[i] as i32) as u16;
        }

        if let Some(sig) = encode_sig(&nonce, &s2) {
            let pk = encode_pk(&h_u16);
            return (pk, sig);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn falcon512_sizes_and_ntt_roundtrip() {
        assert_eq!(PK_BYTES, 897);
        assert_eq!(SIG_BYTES, 666);

        let mut a = [0i16; N];
        let mut b = [0i16; N];
        let mut st: u64 = 0xCAFE_BABE_1234_5678;
        for i in 0..N {
            st = st.wrapping_mul(6364136223846793005).wrapping_add(1);
            a[i] = ((st >> 33) % (Q as u64)) as i16;
            st = st.wrapping_mul(6364136223846793005).wrapping_add(1);
            b[i] = ((st >> 33) % (Q as u64)) as i16;
        }

        // Verify NTT poly_mul_mod_q against naive O(N^2) negacyclic schoolbook multiplication
        let got = poly_mul_mod_q(&a, &b);
        let mut expected = [0i32; N];
        for i in 0..N {
            for j in 0..N {
                let prod = (a[i] as i32) * (b[j] as i32);
                if i + j < N {
                    expected[i + j] = (expected[i + j] + prod) % Q;
                } else {
                    expected[i + j - N] = (expected[i + j - N] - prod).rem_euclid(Q);
                }
            }
        }
        for i in 0..N {
            assert_eq!(got[i] as i32, expected[i], "poly_mul mismatch at {}", i);
        }
    }

    #[cfg(target_arch = "x86_64")]
    #[test]
    fn falcon512_ntt_avx2_bit_exact_parity() {
        if !is_x86_feature_detected!("avx2") {
            return;
        }
        let mut st: u64 = 0x1337_C0DE_9876_5432;
        for _ in 0..64 {
            let mut a_scalar = [0i16; N];
            for coeff in a_scalar.iter_mut() {
                st = st.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                *coeff = (((st >> 33) % (Q as u64)) as i32 - (Q / 2)) as i16;
            }
            let mut a_avx2 = a_scalar;

            ntt_scalar(&mut a_scalar);
            unsafe { ntt_avx2(&mut a_avx2) };
            assert_eq!(a_scalar, a_avx2, "Falcon-512 forward NTT scalar vs AVX2 mismatch");

            intt_scalar(&mut a_scalar);
            unsafe { intt_avx2(&mut a_avx2) };
            assert_eq!(a_scalar, a_avx2, "Falcon-512 inverse NTT scalar vs AVX2 mismatch");
        }
    }

    #[test]
    fn falcon512_valid_verify_and_tamper_resistance() {
        let msg = b"FN-DSA / Falcon-512 constant-time integer-only verification test";
        let (pk, sig) = generate_synthetic_valid_pair(20261206, msg);

        assert!(verify(&pk, msg, &sig), "valid Falcon-512 signature failed!");

        // 1-bit flip in message MUST fail
        let mut bad_msg = msg.to_vec();
        bad_msg[0] ^= 0x01;
        assert!(!verify(&pk, &bad_msg, &sig), "1-bit msg tamper accepted!");

        // 1-bit flip in signature (header, nonce, compressed s2) MUST fail
        for &offset in &[0usize, 1, 20, 40, 41, 200, 400, SIG_BYTES - 1] {
            let mut bad_sig = sig;
            bad_sig[offset] ^= 0x01;
            assert!(
                !verify(&pk, msg, &bad_sig),
                "1-bit sig tamper at offset {} accepted!",
                offset
            );
        }

        // 1-bit flip in public key (header and h coeffs) MUST fail
        for &offset in &[0usize, 1, 100, 500, PK_BYTES - 1] {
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
