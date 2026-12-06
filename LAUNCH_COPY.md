# Launch Copy — `pq-lattice-rs`

Author: Shlok Bendkule (l4rp7) — ORCID: 0009-0004-8376-4387 — https://l4rp7.github.io/

---

## Show HN

**Title:** Show HN: pq-lattice-rs – Zero-dependency pure-Rust AVX2 ML-DSA-65 and integer-only Falcon-512

**Body:**

Hi HN,

I built `pq-lattice-rs`, a zero-dependency, pure-Rust post-quantum cryptography verification and benchmarking crate implementing two lattice signature schemes from scratch:

- **NIST FIPS 202 Keccak-f[1600] + SHAKE128/256** (verified against official NIST KATs)
- **NIST FIPS 204 ML-DSA-65** (full KeyGen, Sign, Verify, and Expanded-PK Batch Verify) with exact Montgomery arithmetic (`qinv = 58728449`) and 8-lane `i32` AVX2 NTT/INTT
- **FN-DSA / Falcon-512 constant-time integer-only verifier** (zero floating-point) with 16-lane `i16` AVX2 NTT/INTT over `Z_12289[X]/(X^512+1)`, SHAKE256 `HashToPoint`, 666-byte Golomb-Rice codec, and exact L2-norm check (`||s1||^2 + ||s2||^2 <= 34,034,726`)

There are zero entries in `[dependencies]`. Both AVX2 NTT/INTT implementations run all butterfly layers in AVX2 registers (using in-lane shuffles/permutes for small strides) and are unit-tested for bit-for-bit parity against the scalar implementations.

Measured numbers on x86_64 (Intel Xeon 6985P-C, `--release`):

- ML-DSA-65 Forward NTT: 943.7 ns (scalar) -> 304.2 ns (AVX2) [3.10x]
- ML-DSA-65 Inverse NTT: 1,408.0 ns (scalar) -> 346.9 ns (AVX2) [4.06x]
- Falcon-512 Forward NTT: 4,069.3 ns (scalar) -> 480.4 ns (AVX2) [8.47x]
- Falcon-512 Inverse NTT: 4,195.2 ns (scalar) -> 470.4 ns (AVX2) [8.92x]
- ML-DSA-65 Verify (cold PK): 144.00 us (6,945 sigs/s)
- ML-DSA-65 Verify (expanded PK): 15.85 us (63,092 sigs/s)
- Falcon-512 Verify (integer-only): 11.33 us (88,235 sigs/s)

One interesting takeaway from benchmarking: cold-PK ML-DSA-65 verify is dominated by expanding the 6x5 matrix A via 30 SHAKE128 calls (~144 us), whereas caching the expanded public key drops verification to 15.85 us (~9x faster)—and integer-only Falcon-512 hits 11.33 us at 666 bytes per signature (vs 3,309 B for ML-DSA-65 and 64 B for Ed25519).

Reproduce in one command:

    cargo test --release && cargo run --release --bin bench_pq

Repo: https://github.com/l4rp7/pq-lattice-rs
Portfolio: https://l4rp7.github.io/ (Shlok Bendkule / l4rp7, ORCID 0009-0004-8376-4387)

Happy to answer questions on the AVX2 butterfly layouts, integer-only Falcon verification, or FIPS 204 packing details!

---

## X / Twitter Thread

**Tweet 1/4:**
Built & open-sourced `pq-lattice-rs`: a zero-dependency, pure-Rust AVX2 Post-Quantum Cryptography verification & benchmark crate.

- Exact NIST FIPS 204 ML-DSA-65 (KeyGen/Sign/Verify/Batch)
- Constant-time, ZERO-float FN-DSA / Falcon-512 verifier
- 0 crates in `[dependencies]`

Repo: https://github.com/l4rp7/pq-lattice-rs

**Tweet 2/4:**
Both lattice NTTs run 100% in AVX2 registers across every butterfly layer—verified bit-for-bit identical to scalar:

- ML-DSA-65 NTT: 943.7 ns -> 304.2 ns (3.10x)
- ML-DSA-65 INTT: 1,408.0 ns -> 346.9 ns (4.06x)
- Falcon-512 NTT (16-lane i16): 4,069.3 ns -> 480.4 ns (8.47x)
- Falcon-512 INTT: 4,195.2 ns -> 470.4 ns (8.92x)

**Tweet 3/4:**
End-to-end verification throughput (Intel Xeon 6985P-C, `--release`):

- ML-DSA-65 Verify (cold PK): 144.00 us (6,945 sigs/s)
- ML-DSA-65 Verify (expanded PK): 15.85 us (63,092 sigs/s)
- Falcon-512 Verify (integer-only): 11.33 us (88,235 sigs/s)

Wire sizes: Ed25519 64 B | Falcon-512 666 B (10.4x) | ML-DSA-65 3,309 B (51.7x).

**Tweet 4/4:**
Reproduce every KAT, AVX2 parity check, 1-bit tamper test, and benchmark in one command:

`cargo test --release && cargo run --release --bin bench_pq`

Built by Shlok Bendkule (l4rp7) | ORCID: 0009-0004-8376-4387 | https://l4rp7.github.io/
