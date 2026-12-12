//! Official NIST ACVP-Server FIPS 203 (ML-KEM-768) & FIPS 204 (ML-DSA-65) KAT integration tests.
//!
//! Vectors sourced verbatim from <https://github.com/usnistgov/ACVP-Server>:
//! - FIPS 203 ML-KEM-768: 25 KeyGen + 25 Encaps + 10 Decaps + 10 dkCheck + 10 ekCheck = 80 vectors
//! - FIPS 204 ML-DSA-65: 25 KeyGen + 30 external pure SigGen (det + hedged) + 30 internal mu SigGen
//!   (det + hedged) + 15 external pure SigVer + 15 internal mu SigVer = 115 vectors

use pq_lattice_rs::{mldsa65, mlkem768};

const FIPS203_DATA: &str = include_str!("vectors/fips203_mlkem768_acvp.txt");
const FIPS204_DATA: &str = include_str!("vectors/fips204_mldsa65_acvp.txt");

fn from_hex(s: &str) -> Vec<u8> {
    assert_eq!(s.len() % 2, 0, "hex string must have even length");
    (0..s.len())
        .step_by(2)
        .map(|i| u8::from_str_radix(&s[i..i + 2], 16).expect("valid hex byte"))
        .collect()
}

fn data_lines(raw: &str) -> impl Iterator<Item = Vec<&str>> {
    raw.lines()
        .filter(|l| !l.is_empty() && !l.starts_with('#'))
        .map(|l| l.split('|').collect::<Vec<_>>())
}

#[test]
fn fips203_mlkem768_acvp_keygen_25() {
    let mut count = 0usize;
    for p in data_lines(FIPS203_DATA).filter(|p| p[0] == "KG") {
        let d: [u8; 32] = from_hex(p[2]).try_into().unwrap();
        let z: [u8; 32] = from_hex(p[3]).try_into().unwrap();
        let exp_ek = from_hex(p[4]);
        let exp_dk = from_hex(p[5]);
        let (ek, dk) = mlkem768::keygen_internal(&d, &z);
        assert_eq!(ek.as_slice(), exp_ek.as_slice(), "ML-KEM-768 KG ek mismatch tcId={}", p[1]);
        assert_eq!(dk.as_slice(), exp_dk.as_slice(), "ML-KEM-768 KG dk mismatch tcId={}", p[1]);
        count += 1;
    }
    assert_eq!(count, 25);
}

#[test]
fn fips203_mlkem768_acvp_encaps_25() {
    let mut count = 0usize;
    for p in data_lines(FIPS203_DATA).filter(|p| p[0] == "ENC") {
        let ek: [u8; mlkem768::EK_BYTES] = from_hex(p[2]).try_into().unwrap();
        let m: [u8; 32] = from_hex(p[3]).try_into().unwrap();
        let exp_c = from_hex(p[4]);
        let exp_k = from_hex(p[5]);
        let (c, k) = mlkem768::encaps_internal(&ek, &m).expect("valid ACVP ek");
        assert_eq!(c.as_slice(), exp_c.as_slice(), "ML-KEM-768 ENC c mismatch tcId={}", p[1]);
        assert_eq!(k.as_slice(), exp_k.as_slice(), "ML-KEM-768 ENC k mismatch tcId={}", p[1]);
        count += 1;
    }
    assert_eq!(count, 25);
}

#[test]
fn fips203_mlkem768_acvp_decaps_10() {
    let mut count = 0usize;
    for p in data_lines(FIPS203_DATA).filter(|p| p[0] == "DEC") {
        let dk: [u8; mlkem768::DK_BYTES] = from_hex(p[2]).try_into().unwrap();
        let c: [u8; mlkem768::CT_BYTES] = from_hex(p[3]).try_into().unwrap();
        let exp_k = from_hex(p[4]);
        let k = mlkem768::decaps_internal(&dk, &c);
        assert_eq!(k.as_slice(), exp_k.as_slice(), "ML-KEM-768 DEC k mismatch tcId={}", p[1]);
        count += 1;
    }
    assert_eq!(count, 10);
}

#[test]
fn fips203_mlkem768_acvp_key_checks_20() {
    let mut dkc = 0usize;
    let mut ekc = 0usize;
    for p in data_lines(FIPS203_DATA) {
        match p[0] {
            "DKC" => {
                let dk: [u8; mlkem768::DK_BYTES] = from_hex(p[2]).try_into().unwrap();
                let exp = p[3] == "1";
                assert_eq!(
                    mlkem768::decapsulation_key_check(&dk),
                    exp,
                    "ML-KEM-768 dkCheck mismatch tcId={}",
                    p[1]
                );
                dkc += 1;
            }
            "EKC" => {
                let ek: [u8; mlkem768::EK_BYTES] = from_hex(p[2]).try_into().unwrap();
                let exp = p[3] == "1";
                assert_eq!(
                    mlkem768::encapsulation_key_check(&ek),
                    exp,
                    "ML-KEM-768 ekCheck mismatch tcId={}",
                    p[1]
                );
                ekc += 1;
            }
            _ => {}
        }
    }
    assert_eq!(dkc, 10);
    assert_eq!(ekc, 10);
}

#[test]
fn fips204_mldsa65_acvp_keygen_25() {
    let mut count = 0usize;
    for p in data_lines(FIPS204_DATA).filter(|p| p[0] == "KG") {
        let seed: [u8; 32] = from_hex(p[2]).try_into().unwrap();
        let exp_pk = from_hex(p[3]);
        let exp_sk = from_hex(p[4]);
        let (pk, sk) = mldsa65::keygen(&seed);
        assert_eq!(pk.as_slice(), exp_pk.as_slice(), "ML-DSA-65 KG pk mismatch tcId={}", p[1]);
        assert_eq!(sk.as_slice(), exp_sk.as_slice(), "ML-DSA-65 KG sk mismatch tcId={}", p[1]);
        count += 1;
    }
    assert_eq!(count, 25);
}

#[test]
fn fips204_mldsa65_acvp_siggen_external_30() {
    let mut det = 0usize;
    let mut hedged = 0usize;
    for p in data_lines(FIPS204_DATA) {
        match p[0] {
            "SGD" => {
                let sk: [u8; mldsa65::SK_BYTES] = from_hex(p[2]).try_into().unwrap();
                let msg = from_hex(p[3]);
                let ctx = from_hex(p[4]);
                let exp_sig = from_hex(p[5]);
                let sig = mldsa65::sign_with_ctx(&sk, &msg, &ctx, &[0u8; 32]);
                assert_eq!(sig.as_slice(), exp_sig.as_slice(), "ML-DSA-65 SGD mismatch tcId={}", p[1]);
                det += 1;
            }
            "SGR" => {
                let sk: [u8; mldsa65::SK_BYTES] = from_hex(p[2]).try_into().unwrap();
                let msg = from_hex(p[3]);
                let ctx = from_hex(p[4]);
                let rnd: [u8; 32] = from_hex(p[5]).try_into().unwrap();
                let exp_sig = from_hex(p[6]);
                let sig = mldsa65::sign_with_ctx(&sk, &msg, &ctx, &rnd);
                assert_eq!(sig.as_slice(), exp_sig.as_slice(), "ML-DSA-65 SGR mismatch tcId={}", p[1]);
                hedged += 1;
            }
            _ => {}
        }
    }
    assert_eq!(det, 15);
    assert_eq!(hedged, 15);
}

#[test]
fn fips204_mldsa65_acvp_siggen_internal_mu_30() {
    let mut det = 0usize;
    let mut hedged = 0usize;
    for p in data_lines(FIPS204_DATA) {
        match p[0] {
            "SGMD" => {
                let sk: [u8; mldsa65::SK_BYTES] = from_hex(p[2]).try_into().unwrap();
                let mu: [u8; 64] = from_hex(p[3]).try_into().unwrap();
                let exp_sig = from_hex(p[4]);
                let sig = mldsa65::sign_internal_mu(&sk, &mu, &[0u8; 32]);
                assert_eq!(sig.as_slice(), exp_sig.as_slice(), "ML-DSA-65 SGMD mismatch tcId={}", p[1]);
                det += 1;
            }
            "SGMR" => {
                let sk: [u8; mldsa65::SK_BYTES] = from_hex(p[2]).try_into().unwrap();
                let mu: [u8; 64] = from_hex(p[3]).try_into().unwrap();
                let rnd: [u8; 32] = from_hex(p[4]).try_into().unwrap();
                let exp_sig = from_hex(p[5]);
                let sig = mldsa65::sign_internal_mu(&sk, &mu, &rnd);
                assert_eq!(sig.as_slice(), exp_sig.as_slice(), "ML-DSA-65 SGMR mismatch tcId={}", p[1]);
                hedged += 1;
            }
            _ => {}
        }
    }
    assert_eq!(det, 15);
    assert_eq!(hedged, 15);
}

#[test]
fn fips204_mldsa65_acvp_sigver_external_and_internal_30() {
    let mut ext = 0usize;
    let mut int_mu = 0usize;
    for p in data_lines(FIPS204_DATA) {
        match p[0] {
            "SV" => {
                let pk: [u8; mldsa65::PK_BYTES] = from_hex(p[2]).try_into().unwrap();
                let msg = from_hex(p[3]);
                let ctx = from_hex(p[4]);
                let sig: [u8; mldsa65::SIG_BYTES] = from_hex(p[5]).try_into().unwrap();
                let exp = p[6] == "1";
                assert_eq!(
                    mldsa65::verify_with_ctx(&pk, &msg, &ctx, &sig),
                    exp,
                    "ML-DSA-65 SV mismatch tcId={}",
                    p[1]
                );
                let expanded = mldsa65::ExpandedPublicKey::from_bytes(&pk);
                assert_eq!(
                    expanded.verify_with_ctx(&msg, &ctx, &sig),
                    exp,
                    "ML-DSA-65 ExpandedPK SV mismatch tcId={}",
                    p[1]
                );
                ext += 1;
            }
            "SVM" => {
                let pk: [u8; mldsa65::PK_BYTES] = from_hex(p[2]).try_into().unwrap();
                let mu: [u8; 64] = from_hex(p[3]).try_into().unwrap();
                let sig: [u8; mldsa65::SIG_BYTES] = from_hex(p[4]).try_into().unwrap();
                let exp = p[5] == "1";
                assert_eq!(
                    mldsa65::verify_internal_mu(&pk, &mu, &sig),
                    exp,
                    "ML-DSA-65 SVM mismatch tcId={}",
                    p[1]
                );
                int_mu += 1;
            }
            _ => {}
        }
    }
    assert_eq!(ext, 15);
    assert_eq!(int_mu, 15);
}
