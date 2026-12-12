//! Reproducible release benchmark suite for `pq-lattice-rs` v0.2.0.
//!
//! Measures (multi-trial median / mean / p95):
//! 1. Scalar vs. AVX2 NTT / INTT latency for:
//!    - ML-KEM-768 (FIPS 203, q = 3,329, n = 256, 16-lane i16 AVX2)
//!    - ML-DSA-65  (FIPS 204, q = 8,380,417, n = 256, 8-lane i32 AVX2)
//!    - Falcon-512 (FN-DSA,   q = 12,289, n = 512, 16-lane i16 AVX2)
//! 2. End-to-End Post-Quantum Operation Throughput:
//!    - ML-KEM-768 KeyGen, Encaps, Decaps
//!    - ML-DSA-65 KeyGen, Sign (deterministic), Verify (cold PK), Verify (expanded PK)
//!    - Falcon-512 integer-only Verify
//! 3. Wire-Size Overhead vs. Classical X25519 / Ed25519
//!
//! Pass `--json` to emit machine-readable JSON alongside human summary.

use pq_lattice_rs::{falcon512, mldsa65, mlkem768};
use std::time::Instant;

#[inline(never)]
fn black_box<T>(x: T) -> T {
    let ptr = &x as *const T;
    // Safety: reading a valid stack value via read_volatile prevents dead-code elimination.
    let val = unsafe { core::ptr::read_volatile(ptr) };
    core::mem::forget(x);
    val
}

#[derive(Clone, Copy)]
struct Stats {
    mean_ns: f64,
    median_ns: f64,
    min_ns: f64,
    p95_ns: f64,
}

fn bench_trials<F: FnMut()>(trials: usize, warmup: usize, iters_per_trial: usize, mut f: F) -> Stats {
    for _ in 0..warmup {
        f();
    }
    let mut samples = Vec::with_capacity(trials);
    for _ in 0..trials {
        let t0 = Instant::now();
        for _ in 0..iters_per_trial {
            f();
        }
        let elapsed_ns = t0.elapsed().as_nanos() as f64 / (iters_per_trial as f64);
        samples.push(elapsed_ns);
    }
    samples.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
    let mean_ns = samples.iter().sum::<f64>() / (samples.len() as f64);
    let mid = samples.len() / 2;
    let median_ns = if samples.len() % 2 == 0 {
        0.5 * (samples[mid - 1] + samples[mid])
    } else {
        samples[mid]
    };
    let min_ns = samples[0];
    let p95_idx = ((samples.len() as f64 * 0.95).ceil() as usize)
        .saturating_sub(1)
        .min(samples.len() - 1);
    let p95_ns = samples[p95_idx];
    Stats {
        mean_ns,
        median_ns,
        min_ns,
        p95_ns,
    }
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let emit_json = args.iter().any(|a| a == "--json");
    let json_path = args
        .windows(2)
        .find(|w| w[0] == "--write-json")
        .map(|w| w[1].clone());

    #[cfg(target_arch = "x86_64")]
    let has_avx2 = is_x86_feature_detected!("avx2");
    #[cfg(not(target_arch = "x86_64"))]
    let has_avx2 = false;

    let trials = 11usize;
    let ntt_iters = 20_000usize; // 11 x 20,000 = 220,000 timed evals per kernel

    // ------------------------------------------------------------------
    // 1A. ML-KEM-768 (FIPS 203) NTT / INTT: Scalar vs. 16-lane AVX2
    // ------------------------------------------------------------------
    let mut st: u64 = 0x1234_5678_9ABC_DEF0;
    let mut kem_poly_base = [0i16; mlkem768::N];
    for c in kem_poly_base.iter_mut() {
        st = st.wrapping_mul(6364136223846793005).wrapping_add(1);
        *c = (((st >> 33) % (mlkem768::Q as u64)) as i16) - (mlkem768::Q / 2);
    }

    let mut kp = kem_poly_base;
    let kem_ntt_scalar = bench_trials(trials, 2_000, ntt_iters, || {
        kp = black_box(kem_poly_base);
        mlkem768::ntt_scalar(&mut kp);
        black_box(kp[0]);
    });
    let kem_intt_scalar = bench_trials(trials, 2_000, ntt_iters, || {
        kp = black_box(kem_poly_base);
        mlkem768::intt_scalar(&mut kp);
        black_box(kp[0]);
    });

    #[cfg(target_arch = "x86_64")]
    let (kem_ntt_avx2, kem_intt_avx2) = if has_avx2 {
        let f_st = bench_trials(trials, 2_000, ntt_iters, || {
            kp = black_box(kem_poly_base);
            unsafe { mlkem768::ntt_avx2(&mut kp) };
            black_box(kp[0]);
        });
        let i_st = bench_trials(trials, 2_000, ntt_iters, || {
            kp = black_box(kem_poly_base);
            unsafe { mlkem768::intt_avx2(&mut kp) };
            black_box(kp[0]);
        });
        (f_st, i_st)
    } else {
        (kem_ntt_scalar, kem_intt_scalar)
    };
    #[cfg(not(target_arch = "x86_64"))]
    let (kem_ntt_avx2, kem_intt_avx2) = (kem_ntt_scalar, kem_intt_scalar);

    // ------------------------------------------------------------------
    // 1B. ML-DSA-65 (FIPS 204) NTT / INTT: Scalar vs. 8-lane AVX2
    // ------------------------------------------------------------------
    let mut ml_poly_base = [0i32; mldsa65::N];
    for c in ml_poly_base.iter_mut() {
        st = st.wrapping_mul(6364136223846793005).wrapping_add(1);
        *c = ((st >> 33) as i32) % mldsa65::Q;
    }

    let mut p = ml_poly_base;
    let ml_ntt_scalar = bench_trials(trials, 2_000, ntt_iters, || {
        p = black_box(ml_poly_base);
        mldsa65::ntt_scalar(&mut p);
        black_box(p[0]);
    });
    let ml_intt_scalar = bench_trials(trials, 2_000, ntt_iters, || {
        p = black_box(ml_poly_base);
        mldsa65::intt_scalar(&mut p);
        black_box(p[0]);
    });

    #[cfg(target_arch = "x86_64")]
    let (ml_ntt_avx2, ml_intt_avx2) = if has_avx2 {
        let f_st = bench_trials(trials, 2_000, ntt_iters, || {
            p = black_box(ml_poly_base);
            unsafe { mldsa65::ntt_avx2(&mut p) };
            black_box(p[0]);
        });
        let i_st = bench_trials(trials, 2_000, ntt_iters, || {
            p = black_box(ml_poly_base);
            unsafe { mldsa65::intt_avx2(&mut p) };
            black_box(p[0]);
        });
        (f_st, i_st)
    } else {
        (ml_ntt_scalar, ml_intt_scalar)
    };
    #[cfg(not(target_arch = "x86_64"))]
    let (ml_ntt_avx2, ml_intt_avx2) = (ml_ntt_scalar, ml_intt_scalar);

    // ------------------------------------------------------------------
    // 1C. Falcon-512 Integer NTT / INTT: Scalar vs. 16-lane AVX2
    // ------------------------------------------------------------------
    let mut fal_poly_base = [0i16; falcon512::N];
    for c in fal_poly_base.iter_mut() {
        st = st.wrapping_mul(6364136223846793005).wrapping_add(1);
        *c = (((st >> 33) % (falcon512::Q as u64)) as i32 - 6144) as i16;
    }

    let mut fp = fal_poly_base;
    let fal_ntt_scalar = bench_trials(trials, 2_000, ntt_iters, || {
        fp = black_box(fal_poly_base);
        falcon512::ntt_scalar(&mut fp);
        black_box(fp[0]);
    });
    let fal_intt_scalar = bench_trials(trials, 2_000, ntt_iters, || {
        fp = black_box(fal_poly_base);
        falcon512::intt_scalar(&mut fp);
        black_box(fp[0]);
    });

    #[cfg(target_arch = "x86_64")]
    let (fal_ntt_avx2, fal_intt_avx2) = if has_avx2 {
        let f_st = bench_trials(trials, 2_000, ntt_iters, || {
            fp = black_box(fal_poly_base);
            unsafe { falcon512::ntt_avx2(&mut fp) };
            black_box(fp[0]);
        });
        let i_st = bench_trials(trials, 2_000, ntt_iters, || {
            fp = black_box(fal_poly_base);
            unsafe { falcon512::intt_avx2(&mut fp) };
            black_box(fp[0]);
        });
        (f_st, i_st)
    } else {
        (fal_ntt_scalar, fal_intt_scalar)
    };
    #[cfg(not(target_arch = "x86_64"))]
    let (fal_ntt_avx2, fal_intt_avx2) = (fal_ntt_scalar, fal_intt_scalar);

    // ------------------------------------------------------------------
    // 2. End-to-End Post-Quantum Operations (Release + AVX2)
    // ------------------------------------------------------------------
    let kem_d = [0x42u8; 32];
    let kem_z = [0x99u8; 32];
    let kem_m = [0x77u8; 32];
    let (kem_ek, kem_dk) = mlkem768::keygen_internal(&kem_d, &kem_z);
    let (kem_ct, kem_ss) = mlkem768::encaps_internal(&kem_ek, &kem_m).unwrap();
    assert_eq!(mlkem768::decaps(&kem_dk, &kem_ct).unwrap(), kem_ss);

    let kem_keygen = bench_trials(trials, 50, 500, || {
        let (ek, _) = mlkem768::keygen_internal(black_box(&kem_d), black_box(&kem_z));
        black_box(ek[0]);
    });
    let kem_encaps = bench_trials(trials, 50, 500, || {
        let (ct, _) = mlkem768::encaps_internal(black_box(&kem_ek), black_box(&kem_m)).unwrap();
        black_box(ct[0]);
    });
    let kem_decaps = bench_trials(trials, 50, 500, || {
        let ss = mlkem768::decaps_internal(black_box(&kem_dk), black_box(&kem_ct));
        black_box(ss[0]);
    });

    let seed = [0x5Au8; mldsa65::SEED_BYTES];
    let msg = b"pq-lattice-rs benchmark payload (64 bytes exact test message!!)";
    let (ml_pk, ml_sk) = mldsa65::keygen(&seed);
    let ml_sig = mldsa65::sign(&ml_sk, msg);
    assert!(mldsa65::verify(&ml_pk, msg, &ml_sig));
    let ml_expanded = mldsa65::ExpandedPublicKey::from_bytes(&ml_pk);
    assert!(ml_expanded.verify_with_ctx(msg, &[], &ml_sig));

    let ml_keygen = bench_trials(trials, 20, 100, || {
        let (pk, _) = mldsa65::keygen(black_box(&seed));
        black_box(pk[0]);
    });
    let ml_sign = bench_trials(trials, 20, 100, || {
        let sig = mldsa65::sign(black_box(&ml_sk), black_box(msg));
        black_box(sig[0]);
    });
    let ml_verify = bench_trials(trials, 30, 300, || {
        let ok = mldsa65::verify(black_box(&ml_pk), black_box(msg), black_box(&ml_sig));
        assert!(black_box(ok));
    });
    let ml_verify_exp = bench_trials(trials, 50, 1_000, || {
        let ok = ml_expanded.verify_with_ctx(black_box(msg), &[], black_box(&ml_sig));
        assert!(black_box(ok));
    });

    let (fal_pk, fal_sig) = falcon512::generate_synthetic_valid_pair(20261206, msg);
    assert!(falcon512::verify(&fal_pk, msg, &fal_sig));

    let fal_verify = bench_trials(trials, 50, 1_500, || {
        let ok = falcon512::verify(black_box(&fal_pk), black_box(msg), black_box(&fal_sig));
        assert!(black_box(ok));
    });

    if emit_json || json_path.is_some() {
        use std::fmt::Write as _;
        let mut js = String::new();
        let _ = writeln!(js, "{{");
        let _ = writeln!(js, "  \"crate\": \"pq-lattice-rs\",");
        let _ = writeln!(js, "  \"version\": \"0.2.0\",");
        let _ = writeln!(js, "  \"arch\": \"{}\",", std::env::consts::ARCH);
        let _ = writeln!(js, "  \"avx2_active\": {},", has_avx2);
        let _ = writeln!(js, "  \"trials\": {},", trials);
        let _ = writeln!(js, "  \"ntt_iters_per_trial\": {},", ntt_iters);
        let _ = writeln!(js, "  \"ntt_kernels_ns\": {{");
        let ntt_rows = [
            ("mlkem768_ntt", kem_ntt_scalar, kem_ntt_avx2),
            ("mlkem768_intt", kem_intt_scalar, kem_intt_avx2),
            ("mldsa65_ntt", ml_ntt_scalar, ml_ntt_avx2),
            ("mldsa65_intt", ml_intt_scalar, ml_intt_avx2),
            ("falcon512_ntt", fal_ntt_scalar, fal_ntt_avx2),
            ("falcon512_intt", fal_intt_scalar, fal_intt_avx2),
        ];
        for (idx, (name, sc, av)) in ntt_rows.iter().enumerate() {
            let comma = if idx + 1 < ntt_rows.len() { "," } else { "" };
            let _ = writeln!(
                js,
                "    \"{}\": {{\"scalar_median_ns\": {:.2}, \"scalar_mean_ns\": {:.2}, \"scalar_p95_ns\": {:.2}, \"avx2_median_ns\": {:.2}, \"avx2_mean_ns\": {:.2}, \"avx2_p95_ns\": {:.2}, \"speedup_median\": {:.3}}}{}",
                name,
                sc.median_ns,
                sc.mean_ns,
                sc.p95_ns,
                av.median_ns,
                av.mean_ns,
                av.p95_ns,
                sc.median_ns / av.median_ns,
                comma
            );
        }
        let _ = writeln!(js, "  }},");
        let _ = writeln!(js, "  \"e2e_ops_us\": {{");
        let op_rows = [
            ("mlkem768_keygen", kem_keygen),
            ("mlkem768_encaps", kem_encaps),
            ("mlkem768_decaps", kem_decaps),
            ("mldsa65_keygen", ml_keygen),
            ("mldsa65_sign_det", ml_sign),
            ("mldsa65_verify_cold", ml_verify),
            ("mldsa65_verify_expanded", ml_verify_exp),
            ("falcon512_verify_int", fal_verify),
        ];
        for (idx, (name, st)) in op_rows.iter().enumerate() {
            let comma = if idx + 1 < op_rows.len() { "," } else { "" };
            let med_us = st.median_ns / 1_000.0;
            let _ = writeln!(
                js,
                "    \"{}\": {{\"median_us\": {:.3}, \"mean_us\": {:.3}, \"min_us\": {:.3}, \"p95_us\": {:.3}, \"ops_per_sec_median\": {:.1}}}{}",
                name,
                med_us,
                st.mean_ns / 1_000.0,
                st.min_ns / 1_000.0,
                st.p95_ns / 1_000.0,
                1_000_000.0 / med_us,
                comma
            );
        }
        let _ = writeln!(js, "  }}");
        let _ = writeln!(js, "}}");
        if let Some(ref path) = json_path {
            std::fs::write(path, &js).expect("failed to write benchmark JSON");
        }
        if emit_json {
            print!("{}", js);
            return;
        }
    }

    println!("==================================================================================");
    println!("  pq-lattice-rs v0.2.0 — Zero-Dependency Pure-Rust AVX2 Post-Quantum Benchmarks");
    println!("  Author: Shlok Bendkule (l4rp7) | ORCID: 0009-0004-8376-4387");
    println!("==================================================================================");
    println!("Target arch : {}", std::env::consts::ARCH);
    println!("AVX2 active : {}", has_avx2);
    println!("Methodology : {} independent trials ({} evals/trial for NTT kernels)\n", trials, ntt_iters);

    println!("[1] Scalar vs. AVX2 NTT / INTT Microbenchmarks (Median & p95 across {} trials)", trials);
    println!(
        "  {:<26} | {:>11} | {:>11} | {:>11} | {:>8}",
        "Kernel", "Scalar med", "AVX2 med", "AVX2 p95", "Speedup"
    );
    println!("  {:-<26}-+-{:-<11}-+-{:-<11}-+-{:-<11}-+-{:-<8}", "", "", "", "", "");
    let ntt_display = [
        ("ML-KEM-768 Forward NTT", kem_ntt_scalar, kem_ntt_avx2),
        ("ML-KEM-768 Inverse NTT", kem_intt_scalar, kem_intt_avx2),
        ("ML-DSA-65 Forward NTT", ml_ntt_scalar, ml_ntt_avx2),
        ("ML-DSA-65 Inverse NTT", ml_intt_scalar, ml_intt_avx2),
        ("Falcon-512 Forward NTT", fal_ntt_scalar, fal_ntt_avx2),
        ("Falcon-512 Inverse NTT", fal_intt_scalar, fal_intt_avx2),
    ];
    for (label, sc, av) in &ntt_display {
        println!(
            "  {:<26} | {:>8.1} ns | {:>8.1} ns | {:>8.1} ns | {:>6.2}x",
            label,
            sc.median_ns,
            av.median_ns,
            av.p95_ns,
            sc.median_ns / av.median_ns
        );
    }
    println!();

    println!("[2] End-to-End Post-Quantum Operation Latency & Throughput (Release + AVX2)");
    println!(
        "  {:<32} | {:>11} | {:>11} | {:>14}",
        "Operation", "Median", "p95", "Throughput"
    );
    println!("  {:-<32}-+-{:-<11}-+-{:-<11}-+-{:-<14}", "", "", "", "");
    let e2e_display = [
        ("ML-KEM-768 KeyGen", kem_keygen, "ops/s"),
        ("ML-KEM-768 Encaps", kem_encaps, "ops/s"),
        ("ML-KEM-768 Decaps", kem_decaps, "ops/s"),
        ("ML-DSA-65 KeyGen", ml_keygen, "ops/s"),
        ("ML-DSA-65 Sign (deterministic)", ml_sign, "ops/s"),
        ("ML-DSA-65 Verify (cold PK)", ml_verify, "sigs/s"),
        ("ML-DSA-65 Verify (expanded PK)", ml_verify_exp, "sigs/s"),
        ("Falcon-512 Verify (int-only)", fal_verify, "sigs/s"),
    ];
    for (label, st, unit) in &e2e_display {
        let med_us = st.median_ns / 1_000.0;
        let p95_us = st.p95_ns / 1_000.0;
        println!(
            "  {:<32} | {:>8.2} us | {:>8.2} us | {:>7.0} {}",
            label,
            med_us,
            p95_us,
            1_000_000.0 / med_us,
            unit
        );
    }
    println!();

    println!("[3] Post-Quantum Wire-Size Overhead vs. Classical X25519 / Ed25519");
    println!(
        "  {:<26} | {:>10} | {:>10} | {:>10} | {:>10}",
        "Scheme", "PK / EK", "CT / Sig", "Total", "vs Class."
    );
    println!(
        "  {:-<26}-+-{:-<10}-+-{:-<10}-+-{:-<10}-+-{:-<10}",
        "", "", "", "", ""
    );
    println!(
        "  {:<26} | {:>8} B | {:>8} B | {:>8} B | {:>8.1}x",
        "X25519 (KEM baseline)", 32, 32, 64, 1.0
    );
    println!(
        "  {:<26} | {:>8} B | {:>8} B | {:>8} B | {:>8.1}x",
        "NIST FIPS 203 ML-KEM-768",
        mlkem768::EK_BYTES,
        mlkem768::CT_BYTES,
        mlkem768::EK_BYTES + mlkem768::CT_BYTES,
        (mlkem768::EK_BYTES + mlkem768::CT_BYTES) as f64 / 64.0
    );
    println!(
        "  {:<26} | {:>8} B | {:>8} B | {:>8} B | {:>8.1}x",
        "Ed25519 (Sig baseline)", 32, 64, 96, 1.0
    );
    println!(
        "  {:<26} | {:>8} B | {:>8} B | {:>8} B | {:>8.1}x",
        "FN-DSA / Falcon-512",
        falcon512::PK_BYTES,
        falcon512::SIG_BYTES,
        falcon512::PK_BYTES + falcon512::SIG_BYTES,
        (falcon512::PK_BYTES + falcon512::SIG_BYTES) as f64 / 96.0
    );
    println!(
        "  {:<26} | {:>8} B | {:>8} B | {:>8} B | {:>8.1}x",
        "NIST FIPS 204 ML-DSA-65",
        mldsa65::PK_BYTES,
        mldsa65::SIG_BYTES,
        mldsa65::PK_BYTES + mldsa65::SIG_BYTES,
        (mldsa65::PK_BYTES + mldsa65::SIG_BYTES) as f64 / 96.0
    );
}
