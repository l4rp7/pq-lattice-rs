//! Exact NIST FIPS 202 Keccak-f[1600], SHA3-256, SHA3-512, SHAKE128, and SHAKE256 implementation.
//!
//! Zero external dependencies. Supports both streaming (`absorb` / `finalize` / `squeeze`)
//! and one-shot hash / XOF evaluation.

const RC: [u64; 24] = [
    0x0000_0000_0000_0001,
    0x0000_0000_0000_8082,
    0x8000_0000_0000_808a,
    0x8000_0000_8000_8000,
    0x0000_0000_0000_808b,
    0x0000_0000_8000_0001,
    0x8000_0000_8000_8081,
    0x8000_0000_0000_8009,
    0x0000_0000_0000_008a,
    0x0000_0000_0000_0088,
    0x0000_0000_8000_8009,
    0x0000_0000_8000_000a,
    0x0000_0000_8000_808b,
    0x8000_0000_0000_008b,
    0x8000_0000_0000_8089,
    0x8000_0000_0000_8003,
    0x8000_0000_0000_8002,
    0x8000_0000_0000_0080,
    0x0000_0000_0000_800a,
    0x8000_0000_8000_000a,
    0x8000_0000_8000_8081,
    0x8000_0000_0000_8080,
    0x0000_0000_8000_0001,
    0x8000_0000_8000_8008,
];

const RHO: [u32; 24] = [
    1, 3, 6, 10, 15, 21, 28, 36, 45, 55, 2, 14, 27, 41, 56, 8, 25, 43, 62, 18, 39, 61, 20, 44,
];

const PI: [usize; 24] = [
    10, 7, 11, 17, 18, 3, 5, 16, 8, 21, 24, 4, 15, 23, 19, 13, 12, 2, 20, 14, 22, 9, 6, 1,
];

/// Performs the 24-round Keccak-f[1600] permutation in-place on a 25-lane state.
#[inline]
pub fn keccak_f1600(st: &mut [u64; 25]) {
    for &rc in &RC {
        // Theta
        let mut bc = [0u64; 5];
        for i in 0..5 {
            bc[i] = st[i] ^ st[i + 5] ^ st[i + 10] ^ st[i + 15] ^ st[i + 20];
        }
        for i in 0..5 {
            let t = bc[(i + 4) % 5] ^ bc[(i + 1) % 5].rotate_left(1);
            for j in (0..25).step_by(5) {
                st[j + i] ^= t;
            }
        }

        // Rho + Pi
        let mut t = st[1];
        for i in 0..24 {
            let j = PI[i];
            let tmp = st[j];
            st[j] = t.rotate_left(RHO[i]);
            t = tmp;
        }

        // Chi
        for j in (0..25).step_by(5) {
            let b0 = st[j];
            let b1 = st[j + 1];
            let b2 = st[j + 2];
            let b3 = st[j + 3];
            let b4 = st[j + 4];
            st[j] = b0 ^ ((!b1) & b2);
            st[j + 1] = b1 ^ ((!b2) & b3);
            st[j + 2] = b2 ^ ((!b3) & b4);
            st[j + 3] = b3 ^ ((!b4) & b0);
            st[j + 4] = b4 ^ ((!b0) & b1);
        }

        // Iota
        st[0] ^= rc;
    }
}

#[derive(Clone)]
struct Sponge<const RATE: usize> {
    state: [u64; 25],
    pos: usize,
    finalized: bool,
}

impl<const RATE: usize> Sponge<RATE> {
    #[inline]
    fn new() -> Self {
        Self {
            state: [0u64; 25],
            pos: 0,
            finalized: false,
        }
    }

    #[inline]
    fn xor_byte(&mut self, idx: usize, val: u8) {
        self.state[idx >> 3] ^= (val as u64) << ((idx & 7) << 3);
    }

    #[inline]
    fn get_byte(&self, idx: usize) -> u8 {
        ((self.state[idx >> 3] >> ((idx & 7) << 3)) & 0xFF) as u8
    }

    fn absorb(&mut self, mut data: &[u8]) {
        debug_assert!(!self.finalized, "cannot absorb after finalize");
        while !data.is_empty() {
            if self.pos == 0 && data.len() >= RATE {
                let words = RATE / 8;
                for w in 0..words {
                    let off = w * 8;
                    let lane = u64::from_le_bytes([
                        data[off],
                        data[off + 1],
                        data[off + 2],
                        data[off + 3],
                        data[off + 4],
                        data[off + 5],
                        data[off + 6],
                        data[off + 7],
                    ]);
                    self.state[w] ^= lane;
                }
                keccak_f1600(&mut self.state);
                data = &data[RATE..];
            } else {
                let take = (RATE - self.pos).min(data.len());
                for &b in &data[..take] {
                    self.xor_byte(self.pos, b);
                    self.pos += 1;
                }
                data = &data[take..];
                if self.pos == RATE {
                    keccak_f1600(&mut self.state);
                    self.pos = 0;
                }
            }
        }
    }

    fn finalize(&mut self, domain_sep: u8) {
        if self.finalized {
            return;
        }
        self.xor_byte(self.pos, domain_sep);
        self.xor_byte(RATE - 1, 0x80);
        keccak_f1600(&mut self.state);
        self.pos = 0;
        self.finalized = true;
    }

    fn squeeze(&mut self, mut out: &mut [u8]) {
        debug_assert!(self.finalized, "must finalize before squeeze");
        while !out.is_empty() {
            if self.pos == RATE {
                keccak_f1600(&mut self.state);
                self.pos = 0;
            }
            if self.pos == 0 && out.len() >= RATE {
                let words = RATE / 8;
                for w in 0..words {
                    let bytes = self.state[w].to_le_bytes();
                    out[w * 8..w * 8 + 8].copy_from_slice(&bytes);
                }
                out = &mut out[RATE..];
                self.pos = RATE;
            } else {
                let take = (RATE - self.pos).min(out.len());
                for slot in &mut out[..take] {
                    *slot = self.get_byte(self.pos);
                    self.pos += 1;
                }
                out = &mut out[take..];
            }
        }
    }
}

/// Streaming NIST FIPS 202 SHA3-256 hash function (rate = 136 bytes, domain sep = 0x06).
#[derive(Clone)]
pub struct Sha3_256 {
    inner: Sponge<136>,
}

impl Sha3_256 {
    pub const RATE: usize = 136;

    pub fn new() -> Self {
        Self {
            inner: Sponge::new(),
        }
    }

    pub fn absorb(&mut self, data: &[u8]) {
        self.inner.absorb(data);
    }

    pub fn finalize(mut self) -> [u8; 32] {
        self.inner.finalize(0x06);
        let mut out = [0u8; 32];
        self.inner.squeeze(&mut out);
        out
    }
}

impl Default for Sha3_256 {
    fn default() -> Self {
        Self::new()
    }
}

/// Streaming NIST FIPS 202 SHA3-512 hash function (rate = 72 bytes, domain sep = 0x06).
#[derive(Clone)]
pub struct Sha3_512 {
    inner: Sponge<72>,
}

impl Sha3_512 {
    pub const RATE: usize = 72;

    pub fn new() -> Self {
        Self {
            inner: Sponge::new(),
        }
    }

    pub fn absorb(&mut self, data: &[u8]) {
        self.inner.absorb(data);
    }

    pub fn finalize(mut self) -> [u8; 64] {
        self.inner.finalize(0x06);
        let mut out = [0u8; 64];
        self.inner.squeeze(&mut out);
        out
    }
}

impl Default for Sha3_512 {
    fn default() -> Self {
        Self::new()
    }
}

/// One-shot NIST FIPS 202 SHA3-256 hash.
pub fn sha3_256(input: &[u8]) -> [u8; 32] {
    let mut h = Sha3_256::new();
    h.absorb(input);
    h.finalize()
}

/// One-shot NIST FIPS 202 SHA3-512 hash.
pub fn sha3_512(input: &[u8]) -> [u8; 64] {
    let mut h = Sha3_512::new();
    h.absorb(input);
    h.finalize()
}

/// Streaming NIST FIPS 202 SHAKE128 extendable-output function (rate = 168 bytes).
#[derive(Clone)]
pub struct Shake128 {
    inner: Sponge<168>,
}

impl Shake128 {
    pub const RATE: usize = 168;

    pub fn new() -> Self {
        Self {
            inner: Sponge::new(),
        }
    }

    pub fn absorb(&mut self, data: &[u8]) {
        self.inner.absorb(data);
    }

    pub fn finalize(&mut self) {
        self.inner.finalize(0x1F);
    }

    pub fn squeeze(&mut self, out: &mut [u8]) {
        self.inner.squeeze(out);
    }
}

impl Default for Shake128 {
    fn default() -> Self {
        Self::new()
    }
}

/// Streaming NIST FIPS 202 SHAKE256 extendable-output function (rate = 136 bytes).
#[derive(Clone)]
pub struct Shake256 {
    inner: Sponge<136>,
}

impl Shake256 {
    pub const RATE: usize = 136;

    pub fn new() -> Self {
        Self {
            inner: Sponge::new(),
        }
    }

    pub fn absorb(&mut self, data: &[u8]) {
        self.inner.absorb(data);
    }

    pub fn finalize(&mut self) {
        self.inner.finalize(0x1F);
    }

    pub fn squeeze(&mut self, out: &mut [u8]) {
        self.inner.squeeze(out);
    }
}

impl Default for Shake256 {
    fn default() -> Self {
        Self::new()
    }
}

/// One-shot SHAKE128 XOF.
pub fn shake128(input: &[u8], out: &mut [u8]) {
    let mut xof = Shake128::new();
    xof.absorb(input);
    xof.finalize();
    xof.squeeze(out);
}

/// One-shot SHAKE256 XOF.
pub fn shake256(input: &[u8], out: &mut [u8]) {
    let mut xof = Shake256::new();
    xof.absorb(input);
    xof.finalize();
    xof.squeeze(out);
}

#[cfg(test)]
mod tests {
    use super::*;

    fn to_hex(bytes: &[u8]) -> String {
        let mut s = String::with_capacity(bytes.len() * 2);
        for &b in bytes {
            use std::fmt::Write;
            let _ = write!(&mut s, "{:02x}", b);
        }
        s
    }

    #[test]
    fn nist_sha3_kats() {
        // Official NIST FIPS 202 / CSRC SHA3-256 & SHA3-512 test vectors
        assert_eq!(
            to_hex(&sha3_256(b"")),
            "a7ffc6f8bf1ed76651c14756a061d662f580ff4de43b49fa82d80a4b80f8434a"
        );
        assert_eq!(
            to_hex(&sha3_256(b"abc")),
            "3a985da74fe225b2045c172d6bd390bd855f086e3e9d525b46bfe24511431532"
        );
        assert_eq!(
            to_hex(&sha3_512(b"")),
            "a69f73cca23a9ac5c8b567dc185a756e97c982164fe25859e0d1dcc1475c80a615b2123af1f5f94c11e3e9402c3ac558f500199d95b6d3e301758586281dcd26"
        );
        assert_eq!(
            to_hex(&sha3_512(b"abc")),
            "b751850b1a57168a5693cd924b6b096e08f621827444f70d884f5d0240d2712e10e116e9192af3c91a7ec57647e3934057340b4cf408d5a56592f8274eec53f0"
        );
    }

    #[test]
    fn nist_shake128_kats() {
        // Official NIST FIPS 202 / CSRC SHAKE128 test vectors
        let mut out = [0u8; 32];
        shake128(b"", &mut out);
        assert_eq!(
            to_hex(&out),
            "7f9c2ba4e88f827d616045507605853ed73b8093f6efbc88eb1a6eacfa66ef26"
        );

        shake128(b"abc", &mut out);
        assert_eq!(
            to_hex(&out),
            "5881092dd818bf5cf8a3ddb793fbcba74097d5c526a6d35f97b83351940f2cc8"
        );

        // Multi-block input (> 168 bytes)
        let msg200: Vec<u8> = (0u8..200u8).collect();
        shake128(&msg200, &mut out);
        let mut streamed = [0u8; 32];
        let mut xof = Shake128::new();
        xof.absorb(&msg200[..17]);
        xof.absorb(&msg200[17..168]);
        xof.absorb(&msg200[168..]);
        xof.finalize();
        xof.squeeze(&mut streamed[..11]);
        xof.squeeze(&mut streamed[11..]);
        assert_eq!(out, streamed);
    }

    #[test]
    fn nist_shake256_kats() {
        // Official NIST FIPS 202 / CSRC SHAKE256 test vectors
        let mut out64 = [0u8; 64];
        shake256(b"", &mut out64);
        assert_eq!(
            to_hex(&out64),
            "46b9dd2b0ba88d13233b3feb743eeb243fcd52ea62b81b82b50c27646ed5762fd75dc4ddd8c0f200cb05019d67b592f6fc821c49479ab48640292eacb3b7c4be"
        );

        let mut out32 = [0u8; 32];
        shake256(b"abc", &mut out32);
        assert_eq!(
            to_hex(&out32),
            "483366601360a8771c6863080cc4114d8db44530f8f1e1ee4f94ea37e78b5739"
        );

        // Multi-block streaming & squeeze parity (> 136 bytes)
        let msg200: Vec<u8> = (0u8..200u8).collect();
        let mut oneshot = [0u8; 300];
        shake256(&msg200, &mut oneshot);

        let mut streamed = [0u8; 300];
        let mut xof = Shake256::new();
        xof.absorb(&msg200[..50]);
        xof.absorb(&msg200[50..136]);
        xof.absorb(&msg200[136..]);
        xof.finalize();
        xof.squeeze(&mut streamed[..13]);
        xof.squeeze(&mut streamed[13..150]);
        xof.squeeze(&mut streamed[150..]);
        assert_eq!(oneshot, streamed);
    }
}
