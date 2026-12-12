//! # pq-lattice-rs
//!
//! Zero-dependency, pure-Rust Post-Quantum Cryptography library and benchmark suite:
//! - [`keccak`]: Exact Keccak-f\[1600\], SHA3-256, SHA3-512, SHAKE128, and SHAKE256 (NIST FIPS 202).
//! - [`mlkem768`]: Exact NIST FIPS 203 ML-KEM-768 KeyGen, Encaps, Decaps, and key checks
//!   with Montgomery/Barrett arithmetic and bit-exact 16-lane AVX2 SIMD NTT/INTT.
//! - [`mldsa65`]: Exact NIST FIPS 204 ML-DSA-65 KeyGen, Sign, Verify, and Expanded-PK Batch Verify
//!   with Montgomery arithmetic and bit-exact 8-lane AVX2 SIMD NTT/INTT.
//! - [`falcon512`]: Exact constant-time, integer-only FN-DSA / Falcon-512 verifier
//!   (zero floating-point) with scalar + bit-exact 16-lane AVX2 integer NTT over Z_12289\[X\]/(X^512 + 1).
//!
//! Author: Shlok Bendkule (l4rp7) — ORCID 0009-0004-8376-4387 — <https://l4rp7.github.io/>

pub mod falcon512;
pub mod keccak;
pub mod mldsa65;
pub mod mlkem768;
