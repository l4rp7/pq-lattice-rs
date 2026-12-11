# pq-lattice-rs

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25083212.svg)](https://doi.org/10.5281/zenodo.25083212) [![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE) [![ORCID](https://img.shields.io/badge/ORCID-0009--0004--8376--4387-a6ce39.svg)](https://orcid.org/0009-0004-8376-4387)

**Zero-dependency, pure-Rust AVX2 Post-Quantum Cryptography verification and benchmarking crate.**

Implements from scratch—with **zero entries in `[dependencies]`**—the core primitives of two standardized/finalized lattice-based digital signature schemes:

1. **NIST FIPS 202 Keccak-f[1600] + SHAKE128 / SHAKE256** (`src/keccak.rs`) — verified against official NIST CSRC Known-Answer Tests (KATs).
2. **NIST FIPS 204 ML-DSA-65 (Dilithium3)** (`src/mldsa65.rs`) — exact parameters ($q = 8{,}380{,}417$, $n = 256$, $k = 6$, $\ell = 5$, $\eta = 4$, $\gamma_1 = 2^{19}$, $\gamma_2 = (q-1)/32$, $\tau = 49$, $\beta = 196$, $\omega = 55$), exact Montgomery arithmetic ($q^{-1} \bmod 2^{32} = 58{,}728{,}449$), scalar NTT/INTT, **bit-for-bit identical x86_64 AVX2 SIMD NTT/INTT**, full KeyGen, Sign, Verify, and Expanded-PK Batch Verify.
3. **FN-DSA / Falcon-512 Constant-Time Integer-Only Verifier** (`src/falcon512.rs`) — exact $q = 12{,}289$, $n = 512$, **zero floating-point operations in verification**, 16-lane AVX2 integer NTT/INTT over $\mathbb{Z}_{12289}[X]/(X^{512}+1)$ (bit-for-bit identical to scalar), SHAKE256 `HashToPoint`, canonical Golomb-Rice 666-byte signature codec, and exact squared $L_2$-norm bound check ($\|s_1\|^2 + \|s_2\|^2 \le 34{,}034{,}726$).

---

## Quickstart (One Command)

```bash
cargo test --release && cargo run --release --bin bench_pq
```

Runs all 9 unit, KAT, bit-exact AVX2 parity, round-trip, and 1-bit tamper resistance tests, then executes the reproducible release benchmark suite.

---

## Measured Benchmarks

Measured on `x86_64` (`Intel Xeon 6985P-C`, AVX2 enabled, `rustc 1.63.0`, `--release` with `lto = "fat"`):

### 1. Scalar vs. AVX2 NTT / INTT Microbenchmarks (50,000 iterations)

| Kernel | Ring | Scalar | AVX2 | Speedup |
| :--- | :--- | ---: | ---: | ---: |
| ML-DSA-65 Forward NTT | $\mathbb{Z}_{8380417}[X]/(X^{256}+1)$ | 943.7 ns | **304.2 ns** | **3.10x** |
| ML-DSA-65 Inverse NTT | $\mathbb{Z}_{8380417}[X]/(X^{256}+1)$ | 1,408.0 ns | **346.9 ns** | **4.06x** |
| Falcon-512 Forward NTT | $\mathbb{Z}_{12289}[X]/(X^{512}+1)$ | 4,069.3 ns | **480.4 ns** | **8.47x** |
| Falcon-512 Inverse NTT | $\mathbb{Z}_{12289}[X]/(X^{512}+1)$ | 4,195.2 ns | **470.4 ns** | **8.92x** |

### 2. End-to-End Post-Quantum Operation Throughput (Release + AVX2)

| Operation | Latency | Throughput |
| :--- | ---: | ---: |
| ML-DSA-65 KeyGen | 156.79 µs | 6,378 ops/s |
| ML-DSA-65 Sign (deterministic) | 164.88 µs | 6,065 ops/s |
| ML-DSA-65 Verify (cold PK) | 144.00 µs | 6,945 sigs/s |
| ML-DSA-65 Verify (expanded PK / batch) | **15.85 µs** | **63,092 sigs/s** |
| Falcon-512 Verify (integer-only) | **11.33 µs** | **88,235 sigs/s** |

> **Why is Expanded-PK ML-DSA-65 Verify ~9x faster than cold-PK Verify?**
> Cold-PK verification spends most of its time expanding the $6 \times 5$ public matrix $\hat{A}$ via 30 SHAKE128 streams (`ExpandA`). Pre-expanding $\hat{A}$, $\text{tr}$, and $\text{NTT}(t_1 \cdot 2^d)$ amortizes that cost across signatures from the same key (e.g., validator sets, TLS session/cert verification, rollups).

### 3. Signature & Public-Key Wire Overhead vs. ECDSA / Ed25519

| Scheme | Sig Bytes | vs. Ed25519 | PK Bytes | PK + Sig Total |
| :--- | ---: | ---: | ---: | ---: |
| ECDSA P-256 / Ed25519 | 64 B | 1.0x | 32 B | 96 B |
| FN-DSA / Falcon-512 | **666 B** | 10.4x | 897 B | 1,563 B |
| NIST FIPS 204 ML-DSA-65 | **3,309 B** | 51.7x | 1,952 B | 5,261 B |

---

## Architecture

```text
pq-lattice-rs/
├── Cargo.toml            # Zero entries in [dependencies]
├── src/
│   ├── lib.rs            # Public module exports
│   ├── keccak.rs         # NIST FIPS 202 Keccak-f[1600], SHAKE128, SHAKE256
│   ├── mldsa65.rs        # NIST FIPS 204 ML-DSA-65 + 8-lane i32 AVX2 NTT/INTT
│   ├── falcon512.rs      # Integer-only FN-DSA / Falcon-512 + 16-lane i16 AVX2 NTT/INTT
│   └── bin/
│       └── bench_pq.rs   # Reproducible release benchmark binary
├── CITATION.cff
├── LICENSE               # MIT
└── LAUNCH_COPY.md        # Show HN + X launch notes
```

### Design Highlights

- **Zero External Crates:** Every byte of Keccak, Montgomery/Barrett reduction, NTT twiddle generation (compile-time `const fn`), bit-packing, Golomb-Rice decoding, and AVX2 intrinsics lives in ~1,400 lines of auditable Rust.
- **Bit-Exact SIMD Parity:** Both the 8-lane `i32` ML-DSA-65 AVX2 NTT/INTT and the 16-lane `i16` Falcon-512 AVX2 NTT/INTT execute all layers in AVX2 registers (using in-lane shuffles/permutes for stride `< 8` / `< 16`) and are verified bit-for-bit against the scalar reference across randomized polynomials.
- **Zero Floating-Point in Falcon-512 Verification:** Falcon signing requires FFT over $\mathbb{C}$, but verification only needs polynomial multiplication in $\mathbb{Z}_{12289}[X]/(X^{512}+1)$ and an integer $L_2$-norm check—making integer-only verification deterministic, side-channel-resistant, and ideal for constrained or consensus-critical environments.

---

## Verification & Security Tests

`cargo test --release` verifies:
- Official NIST FIPS 202 SHAKE128 & SHAKE256 Known-Answer Tests + multi-block streaming parity.
- ML-DSA-65 compile-time zeta table against FIPS 204 reference constants and exact wire sizes (`PK = 1,952 B`, `SK = 4,032 B`, `SIG = 3,309 B`).
- Bit-for-bit scalar vs. AVX2 parity for both ML-DSA-65 and Falcon-512 forward and inverse NTTs.
- Falcon-512 NTT multiplication parity against schoolbook $O(n^2)$ negacyclic multiplication mod $X^{512}+1$.
- Full ML-DSA-65 KeyGen / Sign / Verify / Batch Verify round-trips.
- Negative 1-bit tamper tests across message, signature, and public key bytes for both ML-DSA-65 and Falcon-512.

> **Disclaimer:** `pq-lattice-rs` is a research, verification, and benchmarking crate. It has not undergone a formal third-party cryptographic audit; do not deploy it as a drop-in production HSM without independent review.

---

## Author & Citation

**Shlok Bendkule (`l4rp7`)**
- ORCID: [0009-0004-8376-4387](https://orcid.org/0009-0004-8376-4387)
- Portfolio: [https://l4rp7.github.io/](https://l4rp7.github.io/)
- Repository: [https://github.com/l4rp7/pq-lattice-rs](https://github.com/l4rp7/pq-lattice-rs)

Licensed under the [MIT License](LICENSE).
