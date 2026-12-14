# pq-lattice-rs

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25083212.svg)](https://doi.org/10.5281/zenodo.25083212) [![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE) [![ORCID](https://img.shields.io/badge/ORCID-0009--0004--8376--4387-a6ce39.svg)](https://orcid.org/0009-0004-8376-4387)

> **Author:** [Shlok Bendkule](https://l4rp7.github.io/) · [ORCID `0009-0004-8376-4387`](https://orcid.org/0009-0004-8376-4387) · [Figshare Preprint DOI](https://doi.org/10.6084/m9.figshare.35306332)

**Zero-dependency, pure-Rust AVX2 Post-Quantum Cryptography verification and benchmarking crate (`v0.2.0`).**

Implements from scratch—with **zero entries in `[dependencies]`**—four NIST-standardized / finalized cryptographic primitives and verifies **195 official NIST ACVP-Server Known-Answer Test (KAT) vectors** offline:

1. **NIST FIPS 202 Keccak-f[1600], SHA3-256, SHA3-512, SHAKE128, SHAKE256** (`src/keccak.rs`) — verified against official NIST CSRC KATs.
2. **NIST FIPS 203 ML-KEM-768 (Kyber-768)** (`src/mlkem768.rs`) — exact parameters ($q = 3{,}329$, $n = 256$, $k = 3$, $\eta_1 = \eta_2 = 2$, $d_u = 10$, $d_v = 4$), Montgomery & Barrett arithmetic, scalar NTT/INTT, **bit-for-bit identical 16-lane `i16` x86_64 AVX2 NTT/INTT**, KeyGen, Encaps, Decaps (constant-time implicit rejection), §7.2 Encapsulation Key Check, and §7.3 Decapsulation Key Check. Verified **80/80** against official NIST ACVP-Server FIPS 203 JSON vectors.
3. **NIST FIPS 204 ML-DSA-65 (Dilithium3)** (`src/mldsa65.rs`) — exact parameters ($q = 8{,}380{,}417$, $n = 256$, $k = 6$, $\ell = 5$, $\eta = 4$, $\gamma_1 = 2^{19}$, $\gamma_2 = (q-1)/32$, $\tau = 49$, $\beta = 196$, $\omega = 55$), Montgomery arithmetic, scalar NTT/INTT, **bit-for-bit identical 8-lane `i32` x86_64 AVX2 NTT/INTT**, KeyGen, external & internal-$\mu$ Sign/Verify, and Expanded-PK Batch Verify. Verified **115/115** against official NIST ACVP-Server FIPS 204 JSON vectors.
4. **FN-DSA / Falcon-512 Constant-Time Integer-Only Verifier** (`src/falcon512.rs`) — exact $q = 12{,}289$, $n = 512$, **zero floating-point operations in verification**, bit-exact 16-lane `i16` AVX2 integer NTT/INTT over $\mathbb{Z}_{12289}[X]/(X^{512}+1)$, SHAKE256 `HashToPoint`, canonical Golomb-Rice 666-byte codec, and exact squared $L_2$-norm bound check ($\|s_1\|^2 + \|s_2\|^2 \le 34{,}034{,}726$).

---

## Quickstart (One Command)

```bash
RUSTFLAGS="-D warnings" cargo test --release && cargo run --release --bin bench_pq
```

Runs all 13 unit tests + 8 integration test groups (**195 official NIST ACVP FIPS 203 & FIPS 204 vectors**, zero warnings), then executes the 11-trial reproducible release benchmark suite (`--json` or `--write-json <path>` for machine-readable output).

---

## Official NIST ACVP KAT Verification Matrix

All vectors are sourced verbatim from [`usnistgov/ACVP-Server`](https://github.com/usnistgov/ACVP-Server) and verified offline by `tests/nist_acvp_kats.rs`:

| Standard | Scheme | ACVP Test Group | Vectors | Result |
| :--- | :--- | :--- | ---: | :--- |
| **NIST FIPS 203** | ML-KEM-768 | `ML-KEM-keyGen-FIPS203` (tgId 2) | 25 | **25/25 PASS** |
| **NIST FIPS 203** | ML-KEM-768 | `ML-KEM-encapDecap-FIPS203` Encaps (tgId 2) | 25 | **25/25 PASS** |
| **NIST FIPS 203** | ML-KEM-768 | `ML-KEM-encapDecap-FIPS203` Decaps VAL (tgId 5) | 10 | **10/10 PASS** |
| **NIST FIPS 203** | ML-KEM-768 | `ML-KEM-encapDecap-FIPS203` dkCheck & ekCheck (tgId 9–10) | 20 | **20/20 PASS** |
| **NIST FIPS 204** | ML-DSA-65 | `ML-DSA-keyGen-FIPS204` (tgId 2) | 25 | **25/25 PASS** |
| **NIST FIPS 204** | ML-DSA-65 | `ML-DSA-sigGen-FIPS204` External Pure Det + Hedged (tgId 3, 15) | 30 | **30/30 PASS** |
| **NIST FIPS 204** | ML-DSA-65 | `ML-DSA-sigGen-FIPS204` Internal-$\mu$ Det + Hedged (tgId 9, 21) | 30 | **30/30 PASS** |
| **NIST FIPS 204** | ML-DSA-65 | `ML-DSA-sigVer-FIPS204` External Pure + Internal-$\mu$ (tgId 3, 9) | 30 | **30/30 PASS** |
| **Total** | | **FIPS 203 + FIPS 204 Official ACVP Suite** | **195** | **195/195 PASS** |

---

## Measured Benchmarks (`v0.2.0`)

Measured on `x86_64` (`Intel Xeon 6985P-C`, AVX2 enabled, `rustc 1.63.0`, `--release` with `lto = "fat"`, 11 independent trials, 20,000 NTT evals/trial = 220,000 timed evals per kernel):

### 1. Scalar vs. AVX2 NTT / INTT Microbenchmarks

| Kernel | Ring | Scalar Median | AVX2 Median | AVX2 p95 | Speedup |
| :--- | :--- | ---: | ---: | ---: | ---: |
| ML-KEM-768 Forward NTT | $\mathbb{Z}_{3329}[X]/(X^{256}+1)$ | 659.9 ns | **160.3 ns** | 163.0 ns | **4.12x** |
| ML-KEM-768 Inverse NTT | $\mathbb{Z}_{3329}[X]/(X^{256}+1)$ | 1,253.8 ns | **171.3 ns** | 171.9 ns | **7.32x** |
| ML-DSA-65 Forward NTT | $\mathbb{Z}_{8380417}[X]/(X^{256}+1)$ | 901.6 ns | **303.1 ns** | 307.8 ns | **2.97x** |
| ML-DSA-65 Inverse NTT | $\mathbb{Z}_{8380417}[X]/(X^{256}+1)$ | 1,393.8 ns | **338.6 ns** | 341.2 ns | **4.12x** |
| Falcon-512 Forward NTT | $\mathbb{Z}_{12289}[X]/(X^{512}+1)$ | 4,312.5 ns | **461.0 ns** | 465.8 ns | **9.36x** |
| Falcon-512 Inverse NTT | $\mathbb{Z}_{12289}[X]/(X^{512}+1)$ | 4,120.7 ns | **450.7 ns** | 462.0 ns | **9.14x** |

### 2. End-to-End Post-Quantum Operation Throughput (Release + AVX2)

| Operation | Median Latency | p95 Latency | Median Throughput |
| :--- | ---: | ---: | ---: |
| ML-KEM-768 KeyGen | **36.22 µs** | 36.71 µs | **27,608 ops/s** |
| ML-KEM-768 Encaps | **39.94 µs** | 40.91 µs | **25,034 ops/s** |
| ML-KEM-768 Decaps (constant-time) | **42.25 µs** | 43.22 µs | **23,668 ops/s** |
| ML-DSA-65 KeyGen | 146.22 µs | 175.98 µs | 6,839 ops/s |
| ML-DSA-65 Sign (deterministic) | 156.95 µs | 159.58 µs | 6,371 ops/s |
| ML-DSA-65 Verify (cold PK) | 134.38 µs | 137.99 µs | 7,442 sigs/s |
| ML-DSA-65 Verify (expanded PK / batch) | **14.77 µs** | 15.06 µs | **67,721 sigs/s** |
| Falcon-512 Verify (integer-only) | **10.58 µs** | 10.88 µs | **94,486 sigs/s** |

### 3. Wire-Size Overhead vs. Classical X25519 / Ed25519

| Scheme | PK / EK | CT / Sig | Total | vs. Classical |
| :--- | ---: | ---: | ---: | ---: |
| X25519 (KEM baseline) | 32 B | 32 B | 64 B | 1.0x |
| NIST FIPS 203 ML-KEM-768 | 1,184 B | 1,088 B | **2,272 B** | 35.5x |
| Ed25519 (Signature baseline) | 32 B | 64 B | 96 B | 1.0x |
| FN-DSA / Falcon-512 | 897 B | 666 B | **1,563 B** | 16.3x |
| NIST FIPS 204 ML-DSA-65 | 1,952 B | 3,309 B | **5,261 B** | 54.8x |

---

## Disclaimer

`pq-lattice-rs` is a research, verification, and benchmarking crate. It has not undergone a formal third-party cryptographic side-channel audit; do not deploy it as a drop-in production HSM without independent review.

## Author & Citation

**Shlok Bendkule (`l4rp7`)**
- ORCID: [0009-0004-8376-4387](https://orcid.org/0009-0004-8376-4387)
- Portfolio: [https://l4rp7.github.io/](https://l4rp7.github.io/)
- Repository: [https://github.com/l4rp7/pq-lattice-rs](https://github.com/l4rp7/pq-lattice-rs)

Licensed under the [MIT License](LICENSE).
