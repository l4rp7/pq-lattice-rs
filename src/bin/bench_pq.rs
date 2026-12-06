//! Reproducible release benchmark suite for `pq-lattice-rs`.
//!
//! Measures:
//! 1. Scalar vs. AVX2 NTT / INTT latency for ML-DSA-65 (q = 8,380,417, n = 256)
//! 2. Scalar vs. AVX2 integer NTT / INTT latency for Falcon-512 (q = 12,289, n = 512)
//! 3. ML-DSA-65 KeyGen, Sign, Verify (cold PK), and Expanded-PK Batch Verify throughput
//! 4. Falcon-512 integer-only Verify throughput
//! 5. Signature & public-key byte overhead vs. ECDSA / Ed25519

use pq_lattice_rs::{falcon512, mldsa65};
use std::time::Instant;

#[inline(never)]
fn black_box<T>(x: T) -> T {
    let ptr = &x as *const T;
    // Safety: reading a valid stack value via read_volatile prevents dead-code elimination.
    let val = unsafe { core::ptr::read_volatile(ptr) };
    core::mem::forget(x);
    val
}

fn bench_ns<F: FnMut()>(warmup: usize, iters: usize, mut f: F) -> f64 {
    for _ in 0..warmup {
        f();
    }
    let t0 = Instant::now();
    for _ in 0..iters {
        f();
    }
    let elapsed = t0.elapsed();
    elapsed.as_nanos() as f64 / (iters as f64)
}

fn main() {
    println!("==========================================================================");
    println!("  pq-lattice-rs — Zero-Dependency Pure-Rust AVX2 Post-Quantum Benchmarks");
    println!("  Author: Shlok Bendkule (l4rp7) | ORCID: 0009-0004-8376-4387");
    println!("==========================================================================");

    #[cfg(target_arch = "x86_64")]
    let has_avx2 = is_x86_feature_detected!("avx2");
    #[cfg(not(target_arch = "x86_64"))]
    let has_avx2 = false;

    println!("Target arch : {}", std::env::consts::ARCH);
    println!("AVX2 active : {}\n", has_avx2);

    // ------------------------------------------------------------------
    // 1. ML-DSA-65 NTT / INTT: Scalar vs. AVX2
    // ------------------------------------------------------------------
    let mut ml_poly_base = [0i32; mldsa65::N];
    let mut st: u64 = 0x1234_5678_9ABC_DEF0;
    for c in ml_poly_base.iter_mut() {
        st = st.wrapping_mul(6364136223846793005).wrapping_add(1);
        *c = ((st >> 33) as i32) % mldsa65::Q;
    }

    let ntt_iters = 50_000;
    let mut p = ml_poly_base;
    let ml_ntt_scalar_ns = bench_ns(2_000, ntt_iters, || {
        p = black_box(ml_poly_base);
        mldsa65::ntt_scalar(&mut p);
        black_box(p[0]);
    });
    let ml_intt_scalar_ns = bench_ns(2_000, ntt_iters, || {
        p = black_box(ml_poly_base);
        mldsa65::intt_scalar(&mut p);
        black_box(p[0]);
    });

    #[cfg(target_arch = "x86_64")]
    let (ml_ntt_avx2_ns, ml_intt_avx2_ns) = if has_avx2 {
        let f_ns = bench_ns(2_000, ntt_iters, || {
            p = black_box(ml_poly_base);
            unsafe { mldsa65::ntt_avx2(&mut p) };
            black_box(p[0]);
        });
        let i_ns = bench_ns(2_000, ntt_iters, || {
            p = black_box(ml_poly_base);
            unsafe { mldsa65::intt_avx2(&mut p) };
            black_box(p[0]);
        });
        (f_ns, i_ns)
    } else {
        (ml_ntt_scalar_ns, ml_intt_scalar_ns)
    };
    #[cfg(not(target_arch = "x86_64"))]
    let (ml_ntt_avx2_ns, ml_intt_avx2_ns) = (ml_ntt_scalar_ns, ml_intt_scalar_ns);

    // ------------------------------------------------------------------
    // 2. Falcon-512 Integer NTT / INTT: Scalar vs. AVX2
    // ------------------------------------------------------------------
    let mut fal_poly_base = [0i16; falcon512::N];
    for c in fal_poly_base.iter_mut() {
        st = st.wrapping_mul(6364136223846793005).wrapping_add(1);
        *c = (((st >> 33) % (falcon512::Q as u64)) as i32 - 6144) as i16;
    }

    let mut fp = fal_poly_base;
    let fal_ntt_scalar_ns = bench_ns(2_000, ntt_iters, || {
        fp = black_box(fal_poly_base);
        falcon512::ntt_scalar(&mut fp);
        black_box(fp[0]);
    });
    let fal_intt_scalar_ns = bench_ns(2_000, ntt_iters, || {
        fp = black_box(fal_poly_base);
        falcon512::intt_scalar(&mut fp);
        black_box(fp[0]);
    });

    #[cfg(target_arch = "x86_64")]
    let (fal_ntt_avx2_ns, fal_intt_avx2_ns) = if has_avx2 {
        let f_ns = bench_ns(2_000, ntt_iters, || {
            fp = black_box(fal_poly_base);
            unsafe { falcon512::ntt_avx2(&mut fp) };
            black_box(fp[0]);
        });
        let i_ns = bench_ns(2_000, ntt_iters, || {
            fp = black_box(fal_poly_base);
            unsafe { falcon512::intt_avx2(&mut fp) };
            black_box(fp[0]);
        });
        (f_ns, i_ns)
    } else {
        (fal_ntt_scalar_ns, fal_intt_scalar_ns)
    };
    #[cfg(not(target_arch = "x86_64"))]
    let (fal_ntt_avx2_ns, fal_intt_avx2_ns) = (fal_ntt_scalar_ns, fal_intt_scalar_ns);

    println!("[1] NTT / INTT Microbenchmarks (50,000 iterations)");
    println!(
        "  {:<26} | {:>10} | {:>10} | {:>8}",
        "Kernel", "Scalar", "AVX2", "Speedup"
    );
    println!("  {:-<26}-+-{:-<10}-+-{:-<10}-+-{:-<8}", "", "", "", "");
    println!(
        "  {:<26} | {:>7.1} ns | {:>7.1} ns | {:>6.2}x",
        "ML-DSA-65 Forward NTT",
        ml_ntt_scalar_ns,
        ml_ntt_avx2_ns,
        ml_ntt_scalar_ns / ml_ntt_avx2_ns
    );
    println!(
        "  {:<26} | {:>7.1} ns | {:>7.1} ns | {:>6.2}x",
        "ML-DSA-65 Inverse NTT",
        ml_intt_scalar_ns,
        ml_intt_avx2_ns,
        ml_intt_scalar_ns / ml_intt_avx2_ns
    );
    println!(
        "  {:<26} | {:>7.1} ns | {:>7.1} ns | {:>6.2}x",
        "Falcon-512 Forward NTT",
        fal_ntt_scalar_ns,
        fal_ntt_avx2_ns,
        fal_ntt_scalar_ns / fal_ntt_avx2_ns
    );
    println!(
        "  {:<26} | {:>7.1} ns | {:>7.1} ns | {:>6.2}x\n",
        "Falcon-512 Inverse NTT",
        fal_intt_scalar_ns,
        fal_intt_avx2_ns,
        fal_intt_scalar_ns / fal_intt_avx2_ns
    );

    // ------------------------------------------------------------------
    // 3. End-to-End Signature Operations (ML-DSA-65 & Falcon-512)
    // ------------------------------------------------------------------
    let seed = [0x5Au8; mldsa65::SEED_BYTES];
    let msg = b"pq-lattice-rs benchmark payload (64 bytes exact test message!!)";
    let (ml_pk, ml_sk) = mldsa65::keygen(&seed);
    let ml_sig = mldsa65::sign(&ml_sk, msg);
    assert!(mldsa65::verify(&ml_pk, msg, &ml_sig));
    let ml_expanded = mldsa65::ExpandedPublicKey::from_bytes(&ml_pk);
    assert!(ml_expanded.verify_with_ctx(msg, &[], &ml_sig));

    let ml_keygen_us = bench_ns(20, 500, || {
        let (pk, _) = mldsa65::keygen(black_box(&seed));
        black_box(pk[0]);
    }) / 1_000.0;

    let ml_sign_us = bench_ns(20, 300, || {
        let sig = mldsa65::sign(black_box(&ml_sk), black_box(msg));
        black_box(sig[0]);
    }) / 1_000.0;

    let ml_verify_us = bench_ns(50, 2_000, || {
        let ok = mldsa65::verify(black_box(&ml_pk), black_box(msg), black_box(&ml_sig));
        assert!(black_box(ok));
    }) / 1_000.0;

    let ml_verify_expanded_us = bench_ns(100, 5_000, || {
        let ok = ml_expanded.verify_with_ctx(black_box(msg), &[], black_box(&ml_sig));
        assert!(black_box(ok));
    }) / 1_000.0;

    let (fal_pk, fal_sig) = falcon512::generate_synthetic_valid_pair(20261206, msg);
    assert!(falcon512::verify(&fal_pk, msg, &fal_sig));

    let fal_verify_us = bench_ns(100, 10_000, || {
        let ok = falcon512::verify(black_box(&fal_pk), black_box(msg), black_box(&fal_sig));
        assert!(black_box(ok));
    }) / 1_000.0;

    println!("[2] End-to-End Post-Quantum Operation Throughput (Release + AVX2)");
    println!(
        "  {:<30} | {:>11} | {:>14}",
        "Operation", "Latency", "Throughput"
    );
    println!("  {:-<30}-+-{:-<11}-+-{:-<14}", "", "", "");
    println!(
        "  {:<30} | {:>8.2} us | {:>9.0} ops/s",
        "ML-DSA-65 KeyGen",
        ml_keygen_us,
        1_000_000.0 / ml_keygen_us
    );
    println!(
        "  {:<30} | {:>8.2} us | {:>9.0} ops/s",
        "ML-DSA-65 Sign (deterministic)",
        ml_sign_us,
        1_000_000.0 / ml_sign_us
    );
    println!(
        "  {:<30} | {:>8.2} us | {:>8.0} sigs/s",
        "ML-DSA-65 Verify (cold PK)",
        ml_verify_us,
        1_000_000.0 / ml_verify_us
    );
    println!(
        "  {:<30} | {:>8.2} us | {:>8.0} sigs/s",
        "ML-DSA-65 Verify (expanded PK)",
        ml_verify_expanded_us,
        1_000_000.0 / ml_verify_expanded_us
    );
    println!(
        "  {:<30} | {:>8.2} us | {:>8.0} sigs/s\n",
        "Falcon-512 Verify (int-only)",
        fal_verify_us,
        1_000_000.0 / fal_verify_us
    );

    // ------------------------------------------------------------------
    // 4. Wire-Size Overhead Comparison vs. Classical ECDSA / Ed25519
    // ------------------------------------------------------------------
    let classical_sig = 64usize;
    let classical_pk = 32usize;
    println!("[3] Signature & Public-Key Wire Overhead vs. ECDSA / Ed25519");
    println!(
        "  {:<26} | {:>10} | {:>10} | {:>10} | {:>10}",
        "Scheme", "Sig Bytes", "vs Ed25519", "PK Bytes", "PK+Sig B"
    );
    println!(
        "  {:-<26}-+-{:-<10}-+-{:-<10}-+-{:-<10}-+-{:-<10}",
        "", "", "", "", ""
    );
    println!(
        "  {:<26} | {:>8} B | {:>9.1}x | {:>8} B | {:>8} B",
        "ECDSA P-256 / Ed25519",
        classical_sig,
        1.0,
        classical_pk,
        classical_sig + classical_pk
    );
    println!(
        "  {:<26} | {:>8} B | {:>9.1}x | {:>8} B | {:>8} B",
        "FN-DSA / Falcon-512",
        falcon512::SIG_BYTES,
        falcon512::SIG_BYTES as f64 / classical_sig as f64,
        falcon512::PK_BYTES,
        falcon512::SIG_BYTES + falcon512::PK_BYTES
    );
    println!(
        "  {:<26} | {:>8} B | {:>9.1}x | {:>8} B | {:>8} B",
        "NIST FIPS 204 ML-DSA-65",
        mldsa65::SIG_BYTES,
        mldsa65::SIG_BYTES as f64 / classical_sig as f64,
        mldsa65::PK_BYTES,
        mldsa65::SIG_BYTES + mldsa65::PK_BYTES
    );
}
