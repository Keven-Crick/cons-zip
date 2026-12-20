// cons-zip: Exact-integer conservation-preserving and
// divergence-free scientific field compression library (self-contained C++20).
// Author: Keven Crick. Internal research artifact.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>
#include <string>
#include <vector>

namespace conszip {

// ---------------------------------------------------------------------------
// Portable deterministic IEEE-754 helpers & crypto/integrity primitives
// ---------------------------------------------------------------------------

inline int64_t det_round(double v) {
    return static_cast<int64_t>(std::floor(v + 0.5));
}

inline double pow2_le(double v) {
    if (!(v > 0.0)) return 0.0;
    int exp = 0;
    double m = std::frexp(v, &exp); // v = m * 2^exp, m in [0.5, 1.0)
    (void)m;
    // 2^(exp - 1) <= v < 2^exp
    return std::ldexp(1.0, exp - 1);
}

inline int64_t floor_div_pow2(int64_t v, int sh) {
    return v >> sh; // C++20 guarantees two's-complement arithmetic shift
}

inline int64_t floor_div(int64_t a, int64_t b) {
    // Assumes b > 0
    int64_t q = a / b;
    int64_t r = a % b;
    if (r < 0) --q;
    return q;
}

// Deterministic pure-arithmetic sin/cos/exp (zero libm cross-ISA drift).
inline double det_sin(double x) {
    constexpr double kPi = 3.141592653589793238462643383279502884;
    constexpr double kTwoPi = 6.283185307179586476925286766559005768;
    constexpr double kHalfPi = 1.570796326794896619231321691639751442;
    double k = std::floor((x + kPi) / kTwoPi);
    x -= k * kTwoPi; // x in [-pi, pi)
    if (x > kHalfPi) x = kPi - x;
    else if (x < -kHalfPi) x = -kPi - x;
    double x2 = x * x;
    // Degree-15 Taylor on [-pi/2, pi/2]: accuracy < 1e-13
    double p = -1.0 / 1307674368000.0;
    p = p * x2 + 1.0 / 6227020800.0;
    p = p * x2 - 1.0 / 39916800.0;
    p = p * x2 + 1.0 / 362880.0;
    p = p * x2 - 1.0 / 5040.0;
    p = p * x2 + 1.0 / 120.0;
    p = p * x2 - 1.0 / 6.0;
    p = p * x2 + 1.0;
    return x * p;
}

inline double det_cos(double x) {
    constexpr double kHalfPi = 1.570796326794896619231321691639751442;
    return det_sin(x + kHalfPi);
}

inline double det_exp_neg(double u) {
    // Computes exp(-u) for u >= 0 deterministically via repeated squaring.
    if (u <= 0.0) return 1.0;
    if (u > 60.0) return 0.0;
    int shifts = 0;
    double s = u;
    while (s > 0.25) {
        s *= 0.5;
        ++shifts;
    }
    double y = -s;
    double p = 1.0 / 40320.0;
    p = p * y + 1.0 / 5040.0;
    p = p * y + 1.0 / 720.0;
    p = p * y + 1.0 / 120.0;
    p = p * y + 1.0 / 24.0;
    p = p * y + 1.0 / 6.0;
    p = p * y + 0.5;
    p = p * y + 1.0;
    p = p * y + 1.0;
    for (int i = 0; i < shifts; ++i) p *= p;
    return p;
}

// IEEE 802.3 CRC32
inline uint32_t crc32_bytes(const uint8_t* data, size_t len) {
    uint32_t crc = 0xFFFFFFFFu;
    for (size_t i = 0; i < len; ++i) {
        crc ^= static_cast<uint32_t>(data[i]);
        for (int b = 0; b < 8; ++b) {
            uint32_t mask = -(crc & 1u);
            crc = (crc >> 1) ^ (0xEDB88320u & mask);
        }
    }
    return ~crc;
}

// FIPS 180-4 SHA-256
class Sha256 {
public:
    Sha256() { reset(); }

    void reset() {
        h_ = {0x6a09e667u, 0xbb67ae85u, 0x3c6ef372u, 0xa54ff53au,
              0x510e527fu, 0x9b05688cu, 0x1f83d9abu, 0x5be0cd19u};
        total_bytes_ = 0;
        buf_len_ = 0;
    }

    void update(const uint8_t* data, size_t len) {
        total_bytes_ += len;
        size_t off = 0;
        if (buf_len_ > 0) {
            size_t take = std::min(len, 64 - buf_len_);
            std::memcpy(buf_.data() + buf_len_, data, take);
            buf_len_ += take;
            off += take;
            if (buf_len_ == 64) {
                compress(buf_.data());
                buf_len_ = 0;
            }
        }
        while (off + 64 <= len) {
            compress(data + off);
            off += 64;
        }
        if (off < len) {
            buf_len_ = len - off;
            std::memcpy(buf_.data(), data + off, buf_len_);
        }
    }

    void update_u64(uint64_t v) {
        uint8_t b[8];
        for (int i = 0; i < 8; ++i) b[i] = static_cast<uint8_t>((v >> (8 * i)) & 0xFFu);
        update(b, 8);
    }

    void update_f32_vec(const std::vector<float>& v) {
        if (v.empty()) return;
        for (float f : v) {
            uint32_t u = 0;
            std::memcpy(&u, &f, 4);
            uint8_t b[4] = {
                static_cast<uint8_t>(u & 0xFFu),
                static_cast<uint8_t>((u >> 8) & 0xFFu),
                static_cast<uint8_t>((u >> 16) & 0xFFu),
                static_cast<uint8_t>((u >> 24) & 0xFFu)
            };
            update(b, 4);
        }
    }

    std::string hex_digest() {
        uint64_t bit_len = total_bytes_ * 8ULL;
        uint8_t pad = 0x80u;
        update(&pad, 1);
        uint8_t zero = 0;
        while (buf_len_ != 56) update(&zero, 1);
        uint8_t len_be[8];
        for (int i = 0; i < 8; ++i) {
            len_be[7 - i] = static_cast<uint8_t>((bit_len >> (8 * i)) & 0xFFu);
        }
        update(len_be, 8);
        static constexpr char kHex[] = "0123456789abcdef";
        std::string out(64, '0');
        for (int i = 0; i < 8; ++i) {
            uint32_t w = h_[i];
            for (int j = 0; j < 8; ++j) {
                out[i * 8 + (7 - j)] = kHex[(w >> (4 * j)) & 0xFu];
            }
        }
        return out;
    }

private:
    static inline uint32_t rotr(uint32_t x, int n) { return (x >> n) | (x << (32 - n)); }

    void compress(const uint8_t blk[64]) {
        static constexpr uint32_t K[64] = {
            0x428a2f98u,0x71374491u,0xb5c0fbcfu,0xe9b5dba5u,0x3956c25bu,0x59f111f1u,0x923f82a4u,0xab1c5ed5u,
            0xd807aa98u,0x12835b01u,0x243185beu,0x550c7dc3u,0x72be5d74u,0x80deb1feu,0x9bdc06a7u,0xc19bf174u,
            0xe49b69c1u,0xefbe4786u,0x0fc19dc6u,0x240ca1ccu,0x2de92c6fu,0x4a7484aau,0x5cb0a9dcu,0x76f988dau,
            0x983e5152u,0xa831c66du,0xb00327c8u,0xbf597fc7u,0xc6e00bf3u,0xd5a79147u,0x06ca6351u,0x14292967u,
            0x27b70a85u,0x2e1b2138u,0x4d2c6dfcu,0x53380d13u,0x650a7354u,0x766a0abbu,0x81c2c92eu,0x92722c85u,
            0xa2bfe8a1u,0xa81a664bu,0xc24b8b70u,0xc76c51a3u,0xd192e819u,0xd6990624u,0xf40e3585u,0x106aa070u,
            0x19a4c116u,0x1e376c08u,0x2748774cu,0x34b0bcb5u,0x391c0cb3u,0x4ed8aa4au,0x5b9cca4fu,0x682e6ff3u,
            0x748f82eeu,0x78a5636fu,0x84c87814u,0x8cc70208u,0x90befffau,0xa4506cebu,0xbef9a3f7u,0xc67178f2u
        };
        uint32_t w[64];
        for (int i = 0; i < 16; ++i) {
            w[i] = (static_cast<uint32_t>(blk[4 * i]) << 24) |
                   (static_cast<uint32_t>(blk[4 * i + 1]) << 16) |
                   (static_cast<uint32_t>(blk[4 * i + 2]) << 8) |
                   static_cast<uint32_t>(blk[4 * i + 3]);
        }
        for (int i = 16; i < 64; ++i) {
            uint32_t s0 = rotr(w[i - 15], 7) ^ rotr(w[i - 15], 18) ^ (w[i - 15] >> 3);
            uint32_t s1 = rotr(w[i - 2], 17) ^ rotr(w[i - 2], 19) ^ (w[i - 2] >> 10);
            w[i] = w[i - 16] + s0 + w[i - 7] + s1;
        }
        uint32_t a = h_[0], b = h_[1], c = h_[2], d = h_[3];
        uint32_t e = h_[4], f = h_[5], g = h_[6], hh = h_[7];
        for (int i = 0; i < 64; ++i) {
            uint32_t S1 = rotr(e, 6) ^ rotr(e, 11) ^ rotr(e, 25);
            uint32_t ch = (e & f) ^ ((~e) & g);
            uint32_t t1 = hh + S1 + ch + K[i] + w[i];
            uint32_t S0 = rotr(a, 2) ^ rotr(a, 13) ^ rotr(a, 22);
            uint32_t maj = (a & b) ^ (a & c) ^ (b & c);
            uint32_t t2 = S0 + maj;
            hh = g; g = f; f = e; e = d + t1;
            d = c; c = b; b = a; a = t1 + t2;
        }
        h_[0] += a; h_[1] += b; h_[2] += c; h_[3] += d;
        h_[4] += e; h_[5] += f; h_[6] += g; h_[7] += hh;
    }

    std::array<uint32_t, 8> h_{};
    std::array<uint8_t, 64> buf_{};
    uint64_t total_bytes_ = 0;
    size_t buf_len_ = 0;
};

// ---------------------------------------------------------------------------
// Bounded binary reader & writer (fail-closed, zero OOB reads)
// ---------------------------------------------------------------------------

struct ByteWriter {
    std::vector<uint8_t> buf;

    void u8(uint8_t v) { buf.push_back(v); }
    void u16(uint16_t v) {
        buf.push_back(static_cast<uint8_t>(v & 0xFFu));
        buf.push_back(static_cast<uint8_t>((v >> 8) & 0xFFu));
    }
    void u32(uint32_t v) {
        for (int i = 0; i < 4; ++i) buf.push_back(static_cast<uint8_t>((v >> (8 * i)) & 0xFFu));
    }
    void u64(uint64_t v) {
        for (int i = 0; i < 8; ++i) buf.push_back(static_cast<uint8_t>((v >> (8 * i)) & 0xFFu));
    }
    void i64(int64_t v) { u64(static_cast<uint64_t>(v)); }
    void f64(double v) {
        uint64_t u = 0;
        std::memcpy(&u, &v, 8);
        u64(u);
    }
    void varuint(uint64_t v) {
        while (v >= 0x80ULL) {
            buf.push_back(static_cast<uint8_t>((v & 0x7Fu) | 0x80u));
            v >>= 7;
        }
        buf.push_back(static_cast<uint8_t>(v));
    }
    void bytes(const std::vector<uint8_t>& v) {
        buf.insert(buf.end(), v.begin(), v.end());
    }
};

struct ByteReader {
    const uint8_t* p = nullptr;
    const uint8_t* end = nullptr;

    ByteReader(const uint8_t* data, size_t len) : p(data), end(data + len) {}
    size_t rem() const { return static_cast<size_t>(end - p); }

    bool u8(uint8_t& out) {
        if (rem() < 1) return false;
        out = *p++;
        return true;
    }
    bool u16(uint16_t& out) {
        if (rem() < 2) return false;
        out = static_cast<uint16_t>(p[0]) | (static_cast<uint16_t>(p[1]) << 8);
        p += 2;
        return true;
    }
    bool u32(uint32_t& out) {
        if (rem() < 4) return false;
        out = static_cast<uint32_t>(p[0]) |
              (static_cast<uint32_t>(p[1]) << 8) |
              (static_cast<uint32_t>(p[2]) << 16) |
              (static_cast<uint32_t>(p[3]) << 24);
        p += 4;
        return true;
    }
    bool u64(uint64_t& out) {
        if (rem() < 8) return false;
        out = 0;
        for (int i = 0; i < 8; ++i) out |= static_cast<uint64_t>(p[i]) << (8 * i);
        p += 8;
        return true;
    }
    bool i64(int64_t& out) {
        uint64_t u = 0;
        if (!u64(u)) return false;
        out = static_cast<int64_t>(u);
        return true;
    }
    bool f64(double& out) {
        uint64_t u = 0;
        if (!u64(u)) return false;
        std::memcpy(&out, &u, 8);
        return true;
    }
    bool varuint(uint64_t& out) {
        out = 0;
        int shift = 0;
        for (int iter = 0; iter < 10; ++iter) {
            uint8_t b = 0;
            if (!u8(b)) return false;
            if (iter == 9 && b > 1) return false;
            out |= static_cast<uint64_t>(b & 0x7Fu) << shift;
            if ((b & 0x80u) == 0) return true;
            shift += 7;
        }
        return false;
    }
    bool slice(const uint8_t*& ptr, size_t n) {
        if (rem() < n) return false;
        ptr = p;
        p += n;
        return true;
    }
};

// ---------------------------------------------------------------------------
// Portable Order-0 rANS entropy coder (M = 4096, byte-identical across ISAs)
// ---------------------------------------------------------------------------

inline uint64_t zigzag_enc(int64_t v) {
    if (v >= 0) return static_cast<uint64_t>(v) * 2ULL;
    return static_cast<uint64_t>(-(v + 1)) * 2ULL + 1ULL;
}

inline int64_t zigzag_dec(uint64_t u) {
    if ((u & 1ULL) == 0ULL) return static_cast<int64_t>(u >> 1);
    return -static_cast<int64_t>(u >> 1) - 1;
}

inline void rans_encode_symbols(const std::vector<uint8_t>& syms, ByteWriter& out) {
    constexpr uint32_t kProbBits = 12;
    constexpr uint32_t kProbScale = 1u << kProbBits; // 4096
    constexpr uint32_t kRansL = 1u << 16;

    out.u32(static_cast<uint32_t>(syms.size()));
    if (syms.empty()) return;

    std::array<uint32_t, 256> raw{};
    for (uint8_t s : syms) ++raw[s];

    std::array<uint16_t, 256> freq{};
    uint32_t sum_f = 0;
    uint32_t n_active = 0;
    int max_sym = 0;
    uint32_t max_raw = 0;
    const uint64_t total = syms.size();
    for (int s = 0; s < 256; ++s) {
        if (raw[s] > 0) {
            ++n_active;
            uint32_t f = static_cast<uint32_t>((static_cast<uint64_t>(raw[s]) * kProbScale) / total);
            if (f == 0) f = 1;
            freq[s] = static_cast<uint16_t>(f);
            sum_f += f;
            if (raw[s] > max_raw) {
                max_raw = raw[s];
                max_sym = s;
            }
        }
    }
    if (sum_f < kProbScale) {
        freq[max_sym] = static_cast<uint16_t>(freq[max_sym] + (kProbScale - sum_f));
    } else {
        while (sum_f > kProbScale) {
            int best = -1;
            uint16_t best_f = 1;
            for (int s = 0; s < 256; ++s) {
                if (freq[s] > best_f) {
                    best_f = freq[s];
                    best = s;
                }
            }
            --freq[best];
            --sum_f;
        }
    }

    std::array<uint16_t, 257> cum{};
    for (int s = 0; s < 256; ++s) cum[s + 1] = static_cast<uint16_t>(cum[s] + freq[s]);

    std::vector<uint8_t> rbuf;
    rbuf.reserve(syms.size() / 2 + 16);
    uint32_t x = kRansL;
    for (size_t i = syms.size(); i-- > 0;) {
        uint8_t s = syms[i];
        uint32_t f = freq[s];
        uint32_t c = cum[s];
        uint32_t x_max = ((kRansL >> kProbBits) << 8) * f;
        while (x >= x_max) {
            rbuf.push_back(static_cast<uint8_t>(x & 0xFFu));
            x >>= 8;
        }
        x = ((x / f) << kProbBits) + c + (x % f);
    }
    for (int i = 0; i < 4; ++i) rbuf.push_back(static_cast<uint8_t>((x >> (8 * i)) & 0xFFu));

    out.u8(static_cast<uint8_t>(n_active - 1));
    for (int s = 0; s < 256; ++s) {
        if (freq[s] > 0) {
            out.u8(static_cast<uint8_t>(s));
            out.u16(freq[s]);
        }
    }
    out.u32(static_cast<uint32_t>(rbuf.size()));
    out.bytes(rbuf);
}

inline bool rans_decode_symbols(ByteReader& in, size_t max_syms, std::vector<uint8_t>& out) {
    constexpr uint32_t kProbBits = 12;
    constexpr uint32_t kProbScale = 1u << kProbBits;
    constexpr uint32_t kProbMask = kProbScale - 1u;
    constexpr uint32_t kRansL = 1u << 16;

    uint32_t n_syms = 0;
    if (!in.u32(n_syms)) return false;
    if (n_syms > max_syms) return false;
    out.assign(n_syms, 0);
    if (n_syms == 0) return true;

    uint8_t n_act_m1 = 0;
    if (!in.u8(n_act_m1)) return false;
    uint32_t n_active = static_cast<uint32_t>(n_act_m1) + 1u;

    std::array<uint16_t, 256> freq{};
    uint32_t sum_f = 0;
    for (uint32_t i = 0; i < n_active; ++i) {
        uint8_t s = 0;
        uint16_t f = 0;
        if (!in.u8(s) || !in.u16(f)) return false;
        if (f == 0 || freq[s] != 0) return false;
        freq[s] = f;
        sum_f += f;
    }
    if (sum_f != kProbScale) return false;

    std::array<uint16_t, 257> cum{};
    std::array<uint8_t, kProbScale> slot_to_sym{};
    for (int s = 0; s < 256; ++s) {
        cum[s + 1] = static_cast<uint16_t>(cum[s] + freq[s]);
        for (uint32_t slot = cum[s]; slot < cum[s + 1]; ++slot) {
            slot_to_sym[slot] = static_cast<uint8_t>(s);
        }
    }

    uint32_t rlen = 0;
    if (!in.u32(rlen) || rlen < 4) return false;
    const uint8_t* rptr = nullptr;
    if (!in.slice(rptr, rlen)) return false;

    size_t pos = rlen - 4;
    uint32_t x = static_cast<uint32_t>(rptr[pos]) |
                 (static_cast<uint32_t>(rptr[pos + 1]) << 8) |
                 (static_cast<uint32_t>(rptr[pos + 2]) << 16) |
                 (static_cast<uint32_t>(rptr[pos + 3]) << 24);
    if (x < kRansL) return false;

    for (uint32_t i = 0; i < n_syms; ++i) {
        uint32_t slot = x & kProbMask;
        uint8_t s = slot_to_sym[slot];
        out[i] = s;
        x = static_cast<uint32_t>(freq[s]) * (x >> kProbBits) + (slot - cum[s]);
        while (x < kRansL) {
            if (pos == 0) return false;
            x = (x << 8) | static_cast<uint32_t>(rptr[--pos]);
        }
    }
    return pos == 0 && x == kRansL;
}

// Residual stream encoder (supports optional escape flag array via sym=255).
inline void encode_residual_stream(const std::vector<int64_t>& vals,
                                   const std::vector<uint8_t>* is_esc,
                                   ByteWriter& out) {
    std::vector<uint8_t> syms;
    syms.reserve(vals.size());
    ByteWriter big_buf;
    ByteWriter esc_buf;

    size_t i = 0;
    const size_t n = vals.size();
    while (i < n) {
        bool esc = (is_esc != nullptr && (*is_esc)[i] != 0);
        if (esc) {
            syms.push_back(255u);
            esc_buf.varuint(zigzag_enc(vals[i]));
            ++i;
            continue;
        }
        if (vals[i] == 0) {
            size_t run = 0;
            while (i + run < n && run < 32 &&
                   (is_esc == nullptr || (*is_esc)[i + run] == 0) &&
                   vals[i + run] == 0) {
                ++run;
            }
            syms.push_back(static_cast<uint8_t>(run - 1));
            i += run;
        } else {
            uint64_t u = zigzag_enc(vals[i]);
            if (u <= 222ULL) {
                syms.push_back(static_cast<uint8_t>(31ULL + u));
            } else {
                syms.push_back(254u);
                big_buf.varuint(u);
            }
            ++i;
        }
    }
    rans_encode_symbols(syms, out);
    out.u32(static_cast<uint32_t>(big_buf.buf.size()));
    out.bytes(big_buf.buf);
    out.u32(static_cast<uint32_t>(esc_buf.buf.size()));
    out.bytes(esc_buf.buf);
}

inline bool decode_residual_stream(ByteReader& in,
                                   size_t expected_n,
                                   std::vector<int64_t>& vals,
                                   std::vector<uint8_t>* is_esc) {
    std::vector<uint8_t> syms;
    if (!rans_decode_symbols(in, expected_n, syms)) return false;

    uint32_t big_len = 0;
    if (!in.u32(big_len)) return false;
    const uint8_t* big_ptr = nullptr;
    if (!in.slice(big_ptr, big_len)) return false;
    ByteReader big_r(big_ptr, big_len);

    uint32_t esc_len = 0;
    if (!in.u32(esc_len)) return false;
    const uint8_t* esc_ptr = nullptr;
    if (!in.slice(esc_ptr, esc_len)) return false;
    ByteReader esc_r(esc_ptr, esc_len);

    vals.clear();
    vals.reserve(expected_n);
    if (is_esc) {
        is_esc->clear();
        is_esc->reserve(expected_n);
    }

    for (uint8_t s : syms) {
        if (s <= 31u) {
            size_t run = static_cast<size_t>(s) + 1;
            if (vals.size() + run > expected_n) return false;
            vals.insert(vals.end(), run, 0);
            if (is_esc) is_esc->insert(is_esc->end(), run, 0u);
        } else if (s <= 253u) {
            if (vals.size() >= expected_n) return false;
            vals.push_back(zigzag_dec(static_cast<uint64_t>(s) - 31ULL));
            if (is_esc) is_esc->push_back(0u);
        } else if (s == 254u) {
            if (vals.size() >= expected_n) return false;
            uint64_t u = 0;
            if (!big_r.varuint(u)) return false;
            vals.push_back(zigzag_dec(u));
            if (is_esc) is_esc->push_back(0u);
        } else {
            // s == 255: explicit escape residual
            if (!is_esc || vals.size() >= expected_n) return false;
            uint64_t u = 0;
            if (!esc_r.varuint(u)) return false;
            vals.push_back(zigzag_dec(u));
            is_esc->push_back(1u);
        }
    }
    return vals.size() == expected_n && big_r.rem() == 0 && esc_r.rem() == 0;
}

// ---------------------------------------------------------------------------
// Shared 3D indexing & integer hierarchical cubic/linear spline interpolation
// ---------------------------------------------------------------------------

inline size_t idx3(size_t i, size_t j, size_t k, size_t nx, size_t ny) {
    return (k * ny + j) * nx + i;
}

inline int64_t predict_1d_cubic(const std::vector<int64_t>& a,
                                size_t base, size_t step_el,
                                size_t pos, size_t stride, size_t dim) {
    if (pos >= 3 * stride && pos + 3 * stride < dim) {
        int64_t v0 = a[base + (pos - 3 * stride) * step_el];
        int64_t v1 = a[base + (pos - stride) * step_el];
        int64_t v2 = a[base + (pos + stride) * step_el];
        int64_t v3 = a[base + (pos + 3 * stride) * step_el];
        return floor_div_pow2(-v0 + 9 * v1 + 9 * v2 - v3 + 8, 4);
    }
    if (pos + stride < dim) {
        int64_t v1 = a[base + (pos - stride) * step_el];
        int64_t v2 = a[base + (pos + stride) * step_el];
        return floor_div_pow2(v1 + v2 + 1, 1);
    }
    if (pos >= 3 * stride) {
        int64_t v0 = a[base + (pos - 3 * stride) * step_el];
        int64_t v1 = a[base + (pos - stride) * step_el];
        return 2 * v1 - v0;
    }
    return a[base + (pos - stride) * step_el];
}

// Lossless integer 3D hierarchical cubic/linear interpolation (exact over Z).
inline void encode_int3d_hier_cubic(const std::vector<int64_t>& grid,
                                    size_t nx, size_t ny, size_t nz,
                                    ByteWriter& out) {
    size_t max_d = std::max({nx, ny, nz});
    size_t s0 = 1;
    while (s0 * 2 < max_d) s0 *= 2;

    std::vector<int64_t> res;
    res.reserve(nx * ny * nz);

    // Anchor coarse points at stride s0
    for (size_t k = 0; k < nz; k += s0) {
        for (size_t j = 0; j < ny; j += s0) {
            for (size_t i = 0; i < nx; i += s0) {
                res.push_back(grid[idx3(i, j, k, nx, ny)]);
            }
        }
    }
    for (size_t s = s0 / 2; s >= 1; s /= 2) {
        size_t s2 = s * 2;
        // Phase 1: z
        for (size_t j = 0; j < ny; j += s2) {
            for (size_t i = 0; i < nx; i += s2) {
                size_t base = j * nx + i;
                for (size_t k = s; k < nz; k += s2) {
                    int64_t pred = predict_1d_cubic(grid, base, nx * ny, k, s, nz);
                    res.push_back(grid[base + k * nx * ny] - pred);
                }
            }
        }
        // Phase 2: y
        for (size_t k = 0; k < nz; k += s) {
            for (size_t i = 0; i < nx; i += s2) {
                size_t base = k * ny * nx + i;
                for (size_t j = s; j < ny; j += s2) {
                    int64_t pred = predict_1d_cubic(grid, base, nx, j, s, ny);
                    res.push_back(grid[base + j * nx] - pred);
                }
            }
        }
        // Phase 3: x
        for (size_t k = 0; k < nz; k += s) {
            for (size_t j = 0; j < ny; j += s) {
                size_t base = (k * ny + j) * nx;
                for (size_t i = s; i < nx; i += s2) {
                    int64_t pred = predict_1d_cubic(grid, base, 1, i, s, nx);
                    res.push_back(grid[base + i] - pred);
                }
            }
        }
    }
    encode_residual_stream(res, nullptr, out);
}

inline bool decode_int3d_hier_cubic(ByteReader& in,
                                    size_t nx, size_t ny, size_t nz,
                                    std::vector<int64_t>& grid) {
    const size_t total = nx * ny * nz;
    std::vector<int64_t> res;
    if (!decode_residual_stream(in, total, res, nullptr)) return false;

    grid.assign(total, 0);
    size_t max_d = std::max({nx, ny, nz});
    size_t s0 = 1;
    while (s0 * 2 < max_d) s0 *= 2;

    size_t cursor = 0;
    for (size_t k = 0; k < nz; k += s0) {
        for (size_t j = 0; j < ny; j += s0) {
            for (size_t i = 0; i < nx; i += s0) {
                grid[idx3(i, j, k, nx, ny)] = res[cursor++];
            }
        }
    }
    for (size_t s = s0 / 2; s >= 1; s /= 2) {
        size_t s2 = s * 2;
        for (size_t j = 0; j < ny; j += s2) {
            for (size_t i = 0; i < nx; i += s2) {
                size_t base = j * nx + i;
                for (size_t k = s; k < nz; k += s2) {
                    int64_t pred = predict_1d_cubic(grid, base, nx * ny, k, s, nz);
                    grid[base + k * nx * ny] = pred + res[cursor++];
                }
            }
        }
        for (size_t k = 0; k < nz; k += s) {
            for (size_t i = 0; i < nx; i += s2) {
                size_t base = k * ny * nx + i;
                for (size_t j = s; j < ny; j += s2) {
                    int64_t pred = predict_1d_cubic(grid, base, nx, j, s, ny);
                    grid[base + j * nx] = pred + res[cursor++];
                }
            }
        }
        for (size_t k = 0; k < nz; k += s) {
            for (size_t j = 0; j < ny; j += s) {
                size_t base = (k * ny + j) * nx;
                for (size_t i = s; i < nx; i += s2) {
                    int64_t pred = predict_1d_cubic(grid, base, 1, i, s, nx);
                    grid[base + i] = pred + res[cursor++];
                }
            }
        }
    }
    return cursor == total;
}

// ---------------------------------------------------------------------------
// cons-zip SCALAR codec: Degree-4 exact sum-preserving integer lifting tree
// ---------------------------------------------------------------------------

static constexpr uint32_t kMagicScalar = 0x535A4331u; // "1CZS"
static constexpr uint32_t kMagicCurl   = 0x435A4331u; // "1CZC"

struct ScalarHeader {
    uint32_t nx = 0, ny = 0, nz = 0;
    uint32_t box = 8;
    uint8_t nonneg = 0;
    double delta = 0.0;
    double eps = 0.0;
    int64_t global_sum_int = 0;
    int64_t step_coarse = 1;
    int64_t step_leaf = 1;
    uint32_t payload_crc32 = 0;
};

struct ScalarEncodeOut {
    bool ok = false;
    std::vector<uint8_t> chunk;
    std::vector<int64_t> q_ref;       // Sum-preserving lifted integer reference
    std::vector<int64_t> box_sums_ref;
    int64_t global_sum_ref = 0;
    double delta = 0.0;
    size_t escape_count = 0;
    std::string err;
};

struct ScalarDecodeOut {
    bool ok = false;
    ScalarHeader hdr;
    std::vector<int64_t> q_rec;
    std::vector<float> f_rec;
    std::vector<int64_t> box_sums_hdr;
    std::string err;
};

inline bool is_pow2(uint32_t x) { return x > 0 && (x & (x - 1u)) == 0; }

inline int64_t degree4_left_pred(const std::vector<int64_t>& S,
                                 size_t base, size_t stride_el,
                                 size_t idx, size_t dim) {
    int64_t s0 = S[base + idx * stride_el];
    int64_t d_pred = 0;
    if (dim >= 5 && idx >= 2 && idx + 2 < dim) {
        int64_t t1 = S[base + (idx + 1) * stride_el] - S[base + (idx - 1) * stride_el];
        int64_t t2 = S[base + (idx + 2) * stride_el] - S[base + (idx - 2) * stride_el];
        d_pred = floor_div_pow2(22 * t1 - 3 * t2 + 64, 7);
    } else if (dim >= 3 && idx >= 1 && idx + 1 < dim) {
        int64_t t1 = S[base + (idx + 1) * stride_el] - S[base + (idx - 1) * stride_el];
        d_pred = floor_div_pow2(t1 + 4, 3);
    } else if (dim >= 2 && idx == 0) {
        int64_t t1 = S[base + stride_el] - s0;
        d_pred = floor_div_pow2(t1 + 2, 2);
    } else if (dim >= 2 && idx + 1 == dim) {
        int64_t t1 = s0 - S[base + (idx - 1) * stride_el];
        d_pred = floor_div_pow2(t1 + 2, 2);
    }
    return floor_div_pow2(s0 - d_pred, 1);
}

inline ScalarEncodeOut encode_conszip_scalar(const std::vector<float>& field,
                                             uint32_t nx, uint32_t ny, uint32_t nz,
                                             uint32_t box, double eps, bool nonneg) {
    ScalarEncodeOut res;
    if (!is_pow2(nx) || !is_pow2(ny) || !is_pow2(nz) || !is_pow2(box) ||
        box < 2 || nx < box || ny < box || nz < box || !(eps > 0.0) ||
        field.size() != static_cast<size_t>(nx) * ny * nz) {
        res.err = "invalid dimensions or eps";
        return res;
    }

    const size_t N = field.size();
    const double delta = pow2_le(eps / 32.0);
    if (!(delta > 0.0)) {
        res.err = "underflowed delta";
        return res;
    }
    res.delta = delta;

    // Range/overflow guard: ensure sum of all |q_i| stays strictly < 2^62.
    double max_abs = 0.0;
    for (float v : field) {
        if (!std::isfinite(v)) {
            res.err = "non-finite input";
            return res;
        }
        double av = std::fabs(static_cast<double>(v));
        if (av > max_abs) max_abs = av;
    }
    if ((max_abs + eps) / delta >= static_cast<double>(1LL << 40)) {
        res.err = "integer lattice range exceeded";
        return res;
    }

    // Exact per-cell feasible integer intervals [a_i, b_i] checked under float cast.
    std::vector<int64_t> a(N), b(N), q(N);
    for (size_t i = 0; i < N; ++i) {
        double xd = static_cast<double>(field[i]);
        int64_t ai = static_cast<int64_t>(std::ceil((xd - eps) / delta));
        while (std::fabs(static_cast<double>(static_cast<float>(delta * static_cast<double>(ai))) - xd) > eps) {
            ++ai;
        }
        while (std::fabs(static_cast<double>(static_cast<float>(delta * static_cast<double>(ai - 1))) - xd) <= eps) {
            --ai;
        }
        int64_t bi = static_cast<int64_t>(std::floor((xd + eps) / delta));
        while (std::fabs(static_cast<double>(static_cast<float>(delta * static_cast<double>(bi))) - xd) > eps) {
            --bi;
        }
        while (std::fabs(static_cast<double>(static_cast<float>(delta * static_cast<double>(bi + 1))) - xd) <= eps) {
            ++bi;
        }
        if (nonneg && ai < 0) ai = 0;
        if (ai > bi) {
            res.err = "empty feasible cell interval";
            return res;
        }
        a[i] = ai;
        b[i] = bi;
        int64_t qi = det_round(xd / delta);
        q[i] = std::clamp(qi, ai, bi);
    }

    // Sum-preserving box rounding inside every box x box x box cell block.
    const uint32_t bnx = nx / box, bny = ny / box, bnz = nz / box;
    res.box_sums_ref.assign(static_cast<size_t>(bnx) * bny * bnz, 0);
    int64_t global_sum = 0;

    for (uint32_t bk = 0; bk < bnz; ++bk) {
        for (uint32_t bj = 0; bj < bny; ++bj) {
            for (uint32_t bi = 0; bi < bnx; ++bi) {
                double fsum = 0.0;
                int64_t qsum = 0, asum = 0, bsum = 0;
                for (uint32_t dk = 0; dk < box; ++dk) {
                    for (uint32_t dj = 0; dj < box; ++dj) {
                        for (uint32_t di = 0; di < box; ++di) {
                            size_t id = idx3(bi * box + di, bj * box + dj, bk * box + dk, nx, ny);
                            fsum += static_cast<double>(field[id]);
                            qsum += q[id];
                            asum += a[id];
                            bsum += b[id];
                        }
                    }
                }
                int64_t target = std::clamp(det_round(fsum / delta), asum, bsum);
                int64_t diff = target - qsum;
                int64_t sgn = (diff > 0) ? 1 : -1;
                // Pass 0: adjust cells whose float residual aligns with sgn; then any feasible cells
                for (int pass = 0; diff != 0; ++pass) {
                    bool moved = false;
                    for (uint32_t dk = 0; dk < box && diff != 0; ++dk) {
                        for (uint32_t dj = 0; dj < box && diff != 0; ++dj) {
                            for (uint32_t di = 0; di < box && diff != 0; ++di) {
                                size_t id = idx3(bi * box + di, bj * box + dj, bk * box + dk, nx, ny);
                                if (sgn > 0 && q[id] >= b[id]) continue;
                                if (sgn < 0 && q[id] <= a[id]) continue;
                                double frac = static_cast<double>(field[id]) / delta - static_cast<double>(q[id]);
                                if (pass == 0 && ((sgn > 0 && frac <= 0.0) || (sgn < 0 && frac >= 0.0))) continue;
                                q[id] += sgn;
                                diff -= sgn;
                                moved = true;
                            }
                        }
                    }
                    if (!moved && pass > 0) break;
                }
                if (diff != 0) {
                    res.err = "sum-preserving lift failed";
                    return res;
                }
                size_t bid = idx3(bi, bj, bk, bnx, bny);
                res.box_sums_ref[bid] = target;
                global_sum += target;
            }
        }
    }
    res.q_ref = q;
    res.global_sum_ref = global_sum;

    // Build split schedule from (bnx, bny, bnz) -> (nx, ny, nz).
    int log_b = 0;
    for (uint32_t t = box; t > 1; t >>= 1) ++log_b;
    const int n_splits = 3 * log_b;

    struct LevelDims { uint32_t lx, ly, lz; int axis; }; // axis: 2=z, 1=y, 0=x
    std::vector<LevelDims> lvls(n_splits + 1);
    lvls[0] = {bnx, bny, bnz, -1};
    for (int r = 0; r < log_b; ++r) {
        auto prev = lvls[3 * r];
        lvls[3 * r + 1] = {prev.lx, prev.ly, prev.lz * 2, 2};
        lvls[3 * r + 2] = {prev.lx, prev.ly * 2, prev.lz * 2, 1};
        lvls[3 * r + 3] = {prev.lx * 2, prev.ly * 2, prev.lz * 2, 0};
    }

    // Bottom-up exact additive pyramids A_lvl, B_lvl, S_lvl.
    std::vector<std::vector<int64_t>> A_lvl(n_splits + 1), B_lvl(n_splits + 1), S_lvl(n_splits + 1);
    A_lvl[n_splits] = std::move(a);
    B_lvl[n_splits] = std::move(b);
    S_lvl[n_splits] = std::move(q);

    for (int lev = n_splits - 1; lev >= 0; --lev) {
        const auto& pd = lvls[lev];
        const auto& cd = lvls[lev + 1];
        const int axis = cd.axis;
        const size_t pn = static_cast<size_t>(pd.lx) * pd.ly * pd.lz;
        A_lvl[lev].resize(pn);
        B_lvl[lev].resize(pn);
        S_lvl[lev].resize(pn);
        for (uint32_t k = 0; k < pd.lz; ++k) {
            for (uint32_t j = 0; j < pd.ly; ++j) {
                for (uint32_t i = 0; i < pd.lx; ++i) {
                    size_t pid = idx3(i, j, k, pd.lx, pd.ly);
                    size_t l_id = 0, r_id = 0;
                    if (axis == 2) {
                        l_id = idx3(i, j, 2 * k, cd.lx, cd.ly);
                        r_id = idx3(i, j, 2 * k + 1, cd.lx, cd.ly);
                    } else if (axis == 1) {
                        l_id = idx3(i, 2 * j, k, cd.lx, cd.ly);
                        r_id = idx3(i, 2 * j + 1, k, cd.lx, cd.ly);
                    } else {
                        l_id = idx3(2 * i, j, k, cd.lx, cd.ly);
                        r_id = idx3(2 * i + 1, j, k, cd.lx, cd.ly);
                    }
                    A_lvl[lev][pid] = A_lvl[lev + 1][l_id] + A_lvl[lev + 1][r_id];
                    B_lvl[lev][pid] = B_lvl[lev + 1][l_id] + B_lvl[lev + 1][r_id];
                    S_lvl[lev][pid] = S_lvl[lev + 1][l_id] + S_lvl[lev + 1][r_id];
                }
            }
        }
    }

    const int64_t E_est = std::max<int64_t>(1, static_cast<int64_t>(std::floor(eps / delta)));
    const int64_t step_coarse = std::max<int64_t>(1, E_est / 4);
    const int64_t step_leaf = std::max<int64_t>(1, (3 * E_est) / 2);

    // Top-down predictive quantization inside exact non-empty feasible intervals.
    std::vector<int64_t> S_rec = S_lvl[0];
    std::vector<int64_t> detail_vals;
    std::vector<uint8_t> detail_esc;
    detail_vals.reserve(N);
    detail_esc.reserve(N);

    for (int lev = 0; lev < n_splits; ++lev) {
        const auto& pd = lvls[lev];
        const auto& cd = lvls[lev + 1];
        const int axis = cd.axis;
        const bool is_leaf = (lev == n_splits - 1);
        const int64_t step = is_leaf ? step_leaf : step_coarse;

        std::vector<int64_t> S_next(static_cast<size_t>(cd.lx) * cd.ly * cd.lz, 0);
        for (uint32_t k = 0; k < pd.lz; ++k) {
            for (uint32_t j = 0; j < pd.ly; ++j) {
                for (uint32_t i = 0; i < pd.lx; ++i) {
                    size_t pid = idx3(i, j, k, pd.lx, pd.ly);
                    size_t l_id = 0, r_id = 0;
                    size_t base = 0, stride_el = 1, axis_idx = 0, axis_dim = 1;
                    if (axis == 2) {
                        l_id = idx3(i, j, 2 * k, cd.lx, cd.ly);
                        r_id = idx3(i, j, 2 * k + 1, cd.lx, cd.ly);
                        base = static_cast<size_t>(j) * pd.lx + i;
                        stride_el = static_cast<size_t>(pd.lx) * pd.ly;
                        axis_idx = k; axis_dim = pd.lz;
                    } else if (axis == 1) {
                        l_id = idx3(i, 2 * j, k, cd.lx, cd.ly);
                        r_id = idx3(i, 2 * j + 1, k, cd.lx, cd.ly);
                        base = static_cast<size_t>(k) * pd.ly * pd.lx + i;
                        stride_el = pd.lx;
                        axis_idx = j; axis_dim = pd.ly;
                    } else {
                        l_id = idx3(2 * i, j, k, cd.lx, cd.ly);
                        r_id = idx3(2 * i + 1, j, k, cd.lx, cd.ly);
                        base = (static_cast<size_t>(k) * pd.ly + j) * pd.lx;
                        stride_el = 1;
                        axis_idx = i; axis_dim = pd.lx;
                    }

                    int64_t s_cur = S_rec[pid];
                    if (nonneg && s_cur == 0) {
                        S_next[l_id] = 0;
                        S_next[r_id] = 0;
                        continue;
                    }

                    int64_t L_pred = degree4_left_pred(S_rec, base, stride_el, axis_idx, axis_dim);
                    int64_t lo = std::max(A_lvl[lev + 1][l_id], s_cur - B_lvl[lev + 1][r_id]);
                    int64_t hi = std::min(B_lvl[lev + 1][l_id], s_cur - A_lvl[lev + 1][r_id]);
                    if (lo > hi) {
                        res.err = "inductive invariant broken";
                        return res;
                    }
                    int64_t L_mid = lo + ((hi - lo) >> 1);
                    int64_t L_rec = 0;

                    if (is_leaf && L_pred >= lo && L_pred <= hi) {
                        detail_vals.push_back(0);
                        detail_esc.push_back(0u);
                        L_rec = L_pred;
                    } else {
                        int64_t q0 = floor_div(L_mid - L_pred + (step >> 1), step);
                        bool found = false;
                        int64_t best_q = 0;
                        int64_t best_dist = std::numeric_limits<int64_t>::max();
                        for (int64_t dq : {int64_t{0}, int64_t{-1}, int64_t{1}}) {
                            int64_t qc = q0 + dq;
                            int64_t cand = L_pred + qc * step;
                            if (cand >= lo && cand <= hi) {
                                int64_t dist = (cand >= L_mid) ? (cand - L_mid) : (L_mid - cand);
                                int64_t aqc = (qc >= 0) ? qc : -qc;
                                int64_t abq = (best_q >= 0) ? best_q : -best_q;
                                if (!found || dist < best_dist || (dist == best_dist && aqc < abq)) {
                                    found = true;
                                    best_q = qc;
                                    best_dist = dist;
                                }
                            }
                        }
                        if (found) {
                            detail_vals.push_back(best_q);
                            detail_esc.push_back(0u);
                            L_rec = L_pred + best_q * step;
                        } else {
                            detail_vals.push_back(L_mid - L_pred);
                            detail_esc.push_back(1u);
                            L_rec = L_mid;
                            ++res.escape_count;
                        }
                    }
                    S_next[l_id] = L_rec;
                    S_next[r_id] = s_cur - L_rec;
                }
            }
        }
        S_rec = std::move(S_next);
    }

    // Serialize payload: independent box-sums sub-block (for O(1) compressed queries) + detail stream.
    ByteWriter box_w;
    encode_int3d_hier_cubic(res.box_sums_ref, bnx, bny, bnz, box_w);

    ByteWriter det_w;
    det_w.u32(static_cast<uint32_t>(detail_vals.size()));
    encode_residual_stream(detail_vals, &detail_esc, det_w);

    ByteWriter payload;
    payload.u32(static_cast<uint32_t>(box_w.buf.size()));
    payload.bytes(box_w.buf);
    payload.u32(static_cast<uint32_t>(det_w.buf.size()));
    payload.bytes(det_w.buf);

    uint32_t crc = crc32_bytes(payload.buf.data(), payload.buf.size());

    ByteWriter chunk;
    chunk.u32(kMagicScalar);
    chunk.u32(nx);
    chunk.u32(ny);
    chunk.u32(nz);
    chunk.u32(box);
    chunk.u8(nonneg ? 1u : 0u);
    chunk.f64(delta);
    chunk.f64(eps);
    chunk.i64(global_sum);
    chunk.i64(step_coarse);
    chunk.i64(step_leaf);
    chunk.u32(crc);
    chunk.bytes(payload.buf);

    res.chunk = std::move(chunk.buf);
    res.ok = true;
    return res;
}

inline bool query_conszip_scalar_box_sums(const std::vector<uint8_t>& chunk,
                                          ScalarHeader& hdr,
                                          std::vector<int64_t>& box_sums_out,
                                          size_t* bytes_read_for_query = nullptr) {
    ByteReader r(chunk.data(), chunk.size());
    uint32_t magic = 0;
    if (!r.u32(magic) || magic != kMagicScalar) return false;
    if (!r.u32(hdr.nx) || !r.u32(hdr.ny) || !r.u32(hdr.nz) || !r.u32(hdr.box) ||
        !r.u8(hdr.nonneg) || !r.f64(hdr.delta) || !r.f64(hdr.eps) ||
        !r.i64(hdr.global_sum_int) || !r.i64(hdr.step_coarse) ||
        !r.i64(hdr.step_leaf) || !r.u32(hdr.payload_crc32)) {
        return false;
    }
    if (!is_pow2(hdr.nx) || !is_pow2(hdr.ny) || !is_pow2(hdr.nz) || !is_pow2(hdr.box) ||
        hdr.box < 2 || hdr.nx < hdr.box || hdr.ny < hdr.box || hdr.nz < hdr.box ||
        hdr.step_coarse <= 0 || hdr.step_leaf <= 0 || !(hdr.delta > 0.0) || !(hdr.eps > 0.0)) {
        return false;
    }
    uint32_t box_len = 0;
    if (!r.u32(box_len)) return false;
    const uint8_t* box_ptr = nullptr;
    if (!r.slice(box_ptr, box_len)) return false;
    if (bytes_read_for_query) *bytes_read_for_query = static_cast<size_t>(r.p - chunk.data());

    ByteReader br(box_ptr, box_len);
    uint32_t bnx = hdr.nx / hdr.box, bny = hdr.ny / hdr.box, bnz = hdr.nz / hdr.box;
    if (!decode_int3d_hier_cubic(br, bnx, bny, bnz, box_sums_out)) return false;
    if (br.rem() != 0) return false;

    int64_t gsum = 0;
    for (int64_t s : box_sums_out) gsum += s;
    return gsum == hdr.global_sum_int;
}

inline ScalarDecodeOut decode_conszip_scalar(const std::vector<uint8_t>& chunk) {
    ScalarDecodeOut out;
    ByteReader r(chunk.data(), chunk.size());
    uint32_t magic = 0;
    if (!r.u32(magic) || magic != kMagicScalar) {
        out.err = "bad scalar magic";
        return out;
    }
    auto& h = out.hdr;
    if (!r.u32(h.nx) || !r.u32(h.ny) || !r.u32(h.nz) || !r.u32(h.box) ||
        !r.u8(h.nonneg) || !r.f64(h.delta) || !r.f64(h.eps) ||
        !r.i64(h.global_sum_int) || !r.i64(h.step_coarse) ||
        !r.i64(h.step_leaf) || !r.u32(h.payload_crc32)) {
        out.err = "truncated header";
        return out;
    }
    if (!is_pow2(h.nx) || !is_pow2(h.ny) || !is_pow2(h.nz) || !is_pow2(h.box) ||
        h.box < 2 || h.nx < h.box || h.ny < h.box || h.nz < h.box ||
        h.step_coarse <= 0 || h.step_leaf <= 0 || !(h.delta > 0.0) || !(h.eps > 0.0)) {
        out.err = "invalid header params";
        return out;
    }
    // Fail-closed CRC32 verification on full payload.
    uint32_t actual_crc = crc32_bytes(r.p, r.rem());
    if (actual_crc != h.payload_crc32) {
        out.err = "payload CRC32 mismatch";
        return out;
    }

    uint32_t box_len = 0;
    const uint8_t* box_ptr = nullptr;
    if (!r.u32(box_len) || !r.slice(box_ptr, box_len)) {
        out.err = "truncated box_sums";
        return out;
    }
    uint32_t det_len = 0;
    const uint8_t* det_ptr = nullptr;
    if (!r.u32(det_len) || !r.slice(det_ptr, det_len) || r.rem() != 0) {
        out.err = "truncated detail stream";
        return out;
    }

    uint32_t bnx = h.nx / h.box, bny = h.ny / h.box, bnz = h.nz / h.box;
    ByteReader br(box_ptr, box_len);
    if (!decode_int3d_hier_cubic(br, bnx, bny, bnz, out.box_sums_hdr) || br.rem() != 0) {
        out.err = "box_sums decode failed";
        return out;
    }
    int64_t gsum = 0;
    for (int64_t s : out.box_sums_hdr) gsum += s;
    if (gsum != h.global_sum_int) {
        out.err = "header global sum mismatch";
        return out;
    }

    const size_t N = static_cast<size_t>(h.nx) * h.ny * h.nz;
    ByteReader dr(det_ptr, det_len);
    uint32_t n_det = 0;
    if (!dr.u32(n_det) || n_det > N) {
        out.err = "bad detail count";
        return out;
    }
    std::vector<int64_t> detail_vals;
    std::vector<uint8_t> detail_esc;
    if (!decode_residual_stream(dr, n_det, detail_vals, &detail_esc) || dr.rem() != 0) {
        out.err = "detail decode failed";
        return out;
    }

    int log_b = 0;
    for (uint32_t t = h.box; t > 1; t >>= 1) ++log_b;
    const int n_splits = 3 * log_b;
    struct LevelDims { uint32_t lx, ly, lz; int axis; };
    std::vector<LevelDims> lvls(n_splits + 1);
    lvls[0] = {bnx, bny, bnz, -1};
    for (int rr = 0; rr < log_b; ++rr) {
        auto prev = lvls[3 * rr];
        lvls[3 * rr + 1] = {prev.lx, prev.ly, prev.lz * 2, 2};
        lvls[3 * rr + 2] = {prev.lx, prev.ly * 2, prev.lz * 2, 1};
        lvls[3 * rr + 3] = {prev.lx * 2, prev.ly * 2, prev.lz * 2, 0};
    }

    std::vector<int64_t> S_rec = out.box_sums_hdr;
    size_t cursor = 0;
    const bool nonneg = (h.nonneg != 0);

    for (int lev = 0; lev < n_splits; ++lev) {
        const auto& pd = lvls[lev];
        const auto& cd = lvls[lev + 1];
        const int axis = cd.axis;
        const int64_t step = (lev == n_splits - 1) ? h.step_leaf : h.step_coarse;

        std::vector<int64_t> S_next(static_cast<size_t>(cd.lx) * cd.ly * cd.lz, 0);
        for (uint32_t k = 0; k < pd.lz; ++k) {
            for (uint32_t j = 0; j < pd.ly; ++j) {
                for (uint32_t i = 0; i < pd.lx; ++i) {
                    size_t pid = idx3(i, j, k, pd.lx, pd.ly);
                    size_t l_id = 0, r_id = 0;
                    size_t base = 0, stride_el = 1, axis_idx = 0, axis_dim = 1;
                    if (axis == 2) {
                        l_id = idx3(i, j, 2 * k, cd.lx, cd.ly);
                        r_id = idx3(i, j, 2 * k + 1, cd.lx, cd.ly);
                        base = static_cast<size_t>(j) * pd.lx + i;
                        stride_el = static_cast<size_t>(pd.lx) * pd.ly;
                        axis_idx = k; axis_dim = pd.lz;
                    } else if (axis == 1) {
                        l_id = idx3(i, 2 * j, k, cd.lx, cd.ly);
                        r_id = idx3(i, 2 * j + 1, k, cd.lx, cd.ly);
                        base = static_cast<size_t>(k) * pd.ly * pd.lx + i;
                        stride_el = pd.lx;
                        axis_idx = j; axis_dim = pd.ly;
                    } else {
                        l_id = idx3(2 * i, j, k, cd.lx, cd.ly);
                        r_id = idx3(2 * i + 1, j, k, cd.lx, cd.ly);
                        base = (static_cast<size_t>(k) * pd.ly + j) * pd.lx;
                        stride_el = 1;
                        axis_idx = i; axis_dim = pd.lx;
                    }
                    int64_t s_cur = S_rec[pid];
                    if (nonneg && s_cur == 0) {
                        S_next[l_id] = 0;
                        S_next[r_id] = 0;
                        continue;
                    }
                    if (cursor >= detail_vals.size()) {
                        out.err = "detail stream underflow";
                        return out;
                    }
                    int64_t L_pred = degree4_left_pred(S_rec, base, stride_el, axis_idx, axis_dim);
                    int64_t L_rec = detail_esc[cursor]
                                        ? (L_pred + detail_vals[cursor])
                                        : (L_pred + detail_vals[cursor] * step);
                    ++cursor;
                    S_next[l_id] = L_rec;
                    S_next[r_id] = s_cur - L_rec;
                }
            }
        }
        S_rec = std::move(S_next);
    }
    if (cursor != detail_vals.size()) {
        out.err = "trailing detail symbols";
        return out;
    }

    out.q_rec = std::move(S_rec);
    out.f_rec.resize(N);
    for (size_t i = 0; i < N; ++i) {
        out.f_rec[i] = static_cast<float>(h.delta * static_cast<double>(out.q_rec[i]));
    }
    out.ok = true;
    return out;
}

// ---------------------------------------------------------------------------
// cons-zip VECTOR CURL codec: exact staggered-grid div_h(curl_h A) == 0 over Z
// ---------------------------------------------------------------------------

struct StaggeredField {
    uint32_t nx = 0, ny = 0, nz = 0;
    std::vector<float> fx; // (nx+1) * ny * nz
    std::vector<float> fy; // nx * (ny+1) * nz
    std::vector<float> fz; // nx * ny * (nz+1)

    size_t raw_bytes() const { return (fx.size() + fy.size() + fz.size()) * sizeof(float); }
};

struct CurlHeader {
    uint32_t nx = 0, ny = 0, nz = 0;
    double delta_a = 0.0;
    double eps = 0.0;
    int64_t cx = 0, cy = 0, cz = 0;
    uint32_t payload_crc32 = 0;
};

struct CurlEncodeOut {
    bool ok = false;
    std::vector<uint8_t> chunk;
    double delta_a = 0.0;
    double gauge_residual = 0.0;
    std::string err;
};

struct CurlDecodeOut {
    bool ok = false;
    CurlHeader hdr;
    std::vector<int64_t> fx_int, fy_int, fz_int;
    StaggeredField f_rec;
    std::string err;
};

inline CurlEncodeOut encode_conszip_curl(const StaggeredField& fld, double eps) {
    CurlEncodeOut res;
    const uint32_t nx = fld.nx, ny = fld.ny, nz = fld.nz;
    if (nx < 4 || ny < 4 || nz < 4 || !(eps > 0.0) ||
        fld.fx.size() != static_cast<size_t>(nx + 1) * ny * nz ||
        fld.fy.size() != static_cast<size_t>(nx) * (ny + 1) * nz ||
        fld.fz.size() != static_cast<size_t>(nx) * ny * (nz + 1)) {
        res.err = "invalid staggered dimensions";
        return res;
    }

    // Exact tile means in double (div_h(const) == 0).
    double sx = 0.0, sy = 0.0, sz = 0.0;
    for (float v : fld.fx) sx += static_cast<double>(v);
    for (float v : fld.fy) sy += static_cast<double>(v);
    for (float v : fld.fz) sz += static_cast<double>(v);
    double mx0 = sx / static_cast<double>(fld.fx.size());
    double my0 = sy / static_cast<double>(fld.fy.size());
    double mz0 = sz / static_cast<double>(fld.fz.size());

    // Single-pass O(N) axial-gauge (Az = 0) curl inversion in double.
    const size_t ax_nx = nx, ax_ny = ny + 1, ax_nz = nz + 1;
    const size_t ay_nx = nx + 1, ay_ny = ny, ay_nz = nz + 1;
    std::vector<double> ax_d(ax_nx * ax_ny * ax_nz, 0.0);
    std::vector<double> ay_d(ay_nx * ay_ny * ay_nz, 0.0);

    // Ay along z: Fx(i,j,k) - mx0 = Ay(i,j,k) - Ay(i,j,k+1)
    for (uint32_t j = 0; j < ny; ++j) {
        for (uint32_t i = 0; i <= nx; ++i) {
            ay_d[idx3(i, j, 0, ay_nx, ay_ny)] = 0.0;
            for (uint32_t k = 0; k < nz; ++k) {
                double f = static_cast<double>(fld.fx[idx3(i, j, k, nx + 1, ny)]) - mx0;
                ay_d[idx3(i, j, k + 1, ay_nx, ay_ny)] = ay_d[idx3(i, j, k, ay_nx, ay_ny)] - f;
            }
        }
    }
    // Ax base k=0 along y: Fz(i,j,0) - mz0 = -(Ax(i,j+1,0) - Ax(i,j,0))
    for (uint32_t i = 0; i < nx; ++i) {
        ax_d[idx3(i, 0, 0, ax_nx, ax_ny)] = 0.0;
        for (uint32_t j = 0; j < ny; ++j) {
            double f = static_cast<double>(fld.fz[idx3(i, j, 0, nx, ny)]) - mz0;
            ax_d[idx3(i, j + 1, 0, ax_nx, ax_ny)] = ax_d[idx3(i, j, 0, ax_nx, ax_ny)] - f;
        }
    }
    // Ax along z: Fy(i,j,k) - my0 = Ax(i,j,k+1) - Ax(i,j,k)
    for (uint32_t j = 0; j <= ny; ++j) {
        for (uint32_t i = 0; i < nx; ++i) {
            for (uint32_t k = 0; k < nz; ++k) {
                double f = static_cast<double>(fld.fy[idx3(i, j, k, nx, ny + 1)]) - my0;
                ax_d[idx3(i, j, k + 1, ax_nx, ax_ny)] = ax_d[idx3(i, j, k, ax_nx, ax_ny)] + f;
            }
        }
    }

    // Measure actual exact axial-gauge inversion error on Fz.
    double r_gauge = 0.0;
    for (uint32_t k = 0; k <= nz; ++k) {
        for (uint32_t j = 0; j < ny; ++j) {
            for (uint32_t i = 0; i < nx; ++i) {
                double fz_c = (ay_d[idx3(i + 1, j, k, ay_nx, ay_ny)] - ay_d[idx3(i, j, k, ay_nx, ay_ny)]) -
                              (ax_d[idx3(i, j + 1, k, ax_nx, ax_ny)] - ax_d[idx3(i, j, k, ax_nx, ax_ny)]) + mz0;
                r_gauge = std::max(r_gauge, std::fabs(fz_c - static_cast<double>(fld.fz[idx3(i, j, k, nx, ny)])));
            }
        }
    }
    res.gauge_residual = r_gauge;
    if (r_gauge >= 0.25 * eps) {
        res.err = "input field gauge residual exceeds 0.25*eps";
        return res;
    }

    double delta_a = pow2_le((eps * (1.0 - 1e-5) - r_gauge) / 2.0);
    if (!(delta_a > 0.0)) {
        res.err = "underflowed delta_a";
        return res;
    }

    int64_t cx = det_round(mx0 / delta_a);
    int64_t cy = det_round(my0 / delta_a);
    int64_t cz = det_round(mz0 / delta_a);
    double dmx = mx0 - delta_a * static_cast<double>(cx);
    double dmy = my0 - delta_a * static_cast<double>(cy);
    double dmz = mz0 - delta_a * static_cast<double>(cz);

    // Absorb exact mean-rounding shift into (ax_d, ay_d) so curl_h matches F - delta_a*c.
    for (uint32_t k = 0; k <= nz; ++k) {
        for (uint32_t j = 0; j < ny; ++j) {
            for (uint32_t i = 0; i <= nx; ++i) {
                ay_d[idx3(i, j, k, ay_nx, ay_ny)] -= dmx * static_cast<double>(k);
            }
        }
        for (uint32_t j = 0; j <= ny; ++j) {
            for (uint32_t i = 0; i < nx; ++i) {
                ax_d[idx3(i, j, k, ax_nx, ax_ny)] += dmy * static_cast<double>(k) - dmz * static_cast<double>(j);
            }
        }
    }

    // Quantize potentials onto exact integer lattice delta_a.
    std::vector<int64_t> ax_q(ax_d.size()), ay_q(ay_d.size());
    for (size_t idx = 0; idx < ax_d.size(); ++idx) ax_q[idx] = det_round(ax_d[idx] / delta_a);
    for (size_t idx = 0; idx < ay_d.size(); ++idx) ay_q[idx] = det_round(ay_d[idx] / delta_a);

    // Self-check strict Linf after float cast (fail closed if violated).
    for (uint32_t k = 0; k < nz; ++k) {
        for (uint32_t j = 0; j < ny; ++j) {
            for (uint32_t i = 0; i <= nx; ++i) {
                int64_t fi = ay_q[idx3(i, j, k, ay_nx, ay_ny)] - ay_q[idx3(i, j, k + 1, ay_nx, ay_ny)] + cx;
                float fr = static_cast<float>(delta_a * static_cast<double>(fi));
                if (std::fabs(static_cast<double>(fr) - static_cast<double>(fld.fx[idx3(i, j, k, nx + 1, ny)])) > eps) {
                    res.err = "Fx Linf self-check failed";
                    return res;
                }
            }
        }
    }
    for (uint32_t k = 0; k < nz; ++k) {
        for (uint32_t j = 0; j <= ny; ++j) {
            for (uint32_t i = 0; i < nx; ++i) {
                int64_t fi = ax_q[idx3(i, j, k + 1, ax_nx, ax_ny)] - ax_q[idx3(i, j, k, ax_nx, ax_ny)] + cy;
                float fr = static_cast<float>(delta_a * static_cast<double>(fi));
                if (std::fabs(static_cast<double>(fr) - static_cast<double>(fld.fy[idx3(i, j, k, nx, ny + 1)])) > eps) {
                    res.err = "Fy Linf self-check failed";
                    return res;
                }
            }
        }
    }
    for (uint32_t k = 0; k <= nz; ++k) {
        for (uint32_t j = 0; j < ny; ++j) {
            for (uint32_t i = 0; i < nx; ++i) {
                int64_t fi = (ay_q[idx3(i + 1, j, k, ay_nx, ay_ny)] - ay_q[idx3(i, j, k, ay_nx, ay_ny)]) -
                             (ax_q[idx3(i, j + 1, k, ax_nx, ax_ny)] - ax_q[idx3(i, j, k, ax_nx, ax_ny)]) + cz;
                float fr = static_cast<float>(delta_a * static_cast<double>(fi));
                if (std::fabs(static_cast<double>(fr) - static_cast<double>(fld.fz[idx3(i, j, k, nx, ny)])) > eps) {
                    res.err = "Fz Linf self-check failed";
                    return res;
                }
            }
        }
    }

    ByteWriter payload;
    encode_int3d_hier_cubic(ax_q, ax_nx, ax_ny, ax_nz, payload);
    encode_int3d_hier_cubic(ay_q, ay_nx, ay_ny, ay_nz, payload);
    uint32_t crc = crc32_bytes(payload.buf.data(), payload.buf.size());

    ByteWriter chunk;
    chunk.u32(kMagicCurl);
    chunk.u32(nx);
    chunk.u32(ny);
    chunk.u32(nz);
    chunk.f64(delta_a);
    chunk.f64(eps);
    chunk.i64(cx);
    chunk.i64(cy);
    chunk.i64(cz);
    chunk.u32(crc);
    chunk.bytes(payload.buf);

    res.delta_a = delta_a;
    res.chunk = std::move(chunk.buf);
    res.ok = true;
    return res;
}

inline CurlDecodeOut decode_conszip_curl(const std::vector<uint8_t>& chunk) {
    CurlDecodeOut out;
    ByteReader r(chunk.data(), chunk.size());
    uint32_t magic = 0;
    if (!r.u32(magic) || magic != kMagicCurl) {
        out.err = "bad curl magic";
        return out;
    }
    auto& h = out.hdr;
    if (!r.u32(h.nx) || !r.u32(h.ny) || !r.u32(h.nz) ||
        !r.f64(h.delta_a) || !r.f64(h.eps) ||
        !r.i64(h.cx) || !r.i64(h.cy) || !r.i64(h.cz) || !r.u32(h.payload_crc32)) {
        out.err = "truncated curl header";
        return out;
    }
    if (h.nx < 4 || h.ny < 4 || h.nz < 4 || !(h.delta_a > 0.0) || !(h.eps > 0.0)) {
        out.err = "invalid curl header";
        return out;
    }
    if (crc32_bytes(r.p, r.rem()) != h.payload_crc32) {
        out.err = "curl payload CRC32 mismatch";
        return out;
    }

    const size_t ax_nx = h.nx, ax_ny = h.ny + 1, ax_nz = h.nz + 1;
    const size_t ay_nx = h.nx + 1, ay_ny = h.ny, ay_nz = h.nz + 1;
    std::vector<int64_t> ax_q, ay_q;
    if (!decode_int3d_hier_cubic(r, ax_nx, ax_ny, ax_nz, ax_q) ||
        !decode_int3d_hier_cubic(r, ay_nx, ay_ny, ay_nz, ay_q) ||
        r.rem() != 0) {
        out.err = "curl potential decode failed";
        return out;
    }

    out.f_rec.nx = h.nx; out.f_rec.ny = h.ny; out.f_rec.nz = h.nz;
    out.fx_int.resize(static_cast<size_t>(h.nx + 1) * h.ny * h.nz);
    out.fy_int.resize(static_cast<size_t>(h.nx) * (h.ny + 1) * h.nz);
    out.fz_int.resize(static_cast<size_t>(h.nx) * h.ny * (h.nz + 1));
    out.f_rec.fx.resize(out.fx_int.size());
    out.f_rec.fy.resize(out.fy_int.size());
    out.f_rec.fz.resize(out.fz_int.size());

    for (uint32_t k = 0; k < h.nz; ++k) {
        for (uint32_t j = 0; j < h.ny; ++j) {
            for (uint32_t i = 0; i <= h.nx; ++i) {
                size_t id = idx3(i, j, k, h.nx + 1, h.ny);
                int64_t fi = ay_q[idx3(i, j, k, ay_nx, ay_ny)] - ay_q[idx3(i, j, k + 1, ay_nx, ay_ny)] + h.cx;
                out.fx_int[id] = fi;
                out.f_rec.fx[id] = static_cast<float>(h.delta_a * static_cast<double>(fi));
            }
        }
    }
    for (uint32_t k = 0; k < h.nz; ++k) {
        for (uint32_t j = 0; j <= h.ny; ++j) {
            for (uint32_t i = 0; i < h.nx; ++i) {
                size_t id = idx3(i, j, k, h.nx, h.ny + 1);
                int64_t fi = ax_q[idx3(i, j, k + 1, ax_nx, ax_ny)] - ax_q[idx3(i, j, k, ax_nx, ax_ny)] + h.cy;
                out.fy_int[id] = fi;
                out.f_rec.fy[id] = static_cast<float>(h.delta_a * static_cast<double>(fi));
            }
        }
    }
    for (uint32_t k = 0; k <= h.nz; ++k) {
        for (uint32_t j = 0; j < h.ny; ++j) {
            for (uint32_t i = 0; i < h.nx; ++i) {
                size_t id = idx3(i, j, k, h.nx, h.ny);
                int64_t fi = (ay_q[idx3(i + 1, j, k, ay_nx, ay_ny)] - ay_q[idx3(i, j, k, ay_nx, ay_ny)]) -
                             (ax_q[idx3(i, j + 1, k, ax_nx, ax_ny)] - ax_q[idx3(i, j, k, ax_nx, ax_ny)]) + h.cz;
                out.fz_int[id] = fi;
                out.f_rec.fz[id] = static_cast<float>(h.delta_a * static_cast<double>(fi));
            }
        }
    }
    out.ok = true;
    return out;
}

// ---------------------------------------------------------------------------
// Matched compiled baselines (identical vendored rANS backend)
// ---------------------------------------------------------------------------

struct BaselineOut {
    std::vector<uint8_t> bytes;
    std::vector<float> rec;
    int qp_iters = 0;
};

// Baseline A: Unconstrained 3D Lorenzo + uniform quantizer + rANS (SZ-style)
inline BaselineOut run_lorenzo_rans(const std::vector<float>& field,
                                    uint32_t nx, uint32_t ny, uint32_t nz,
                                    double eps) {
    BaselineOut out;
    const size_t N = field.size();
    const double step = 2.0 * eps * (1.0 - 1e-6);
    std::vector<double> rec(N, 0.0);
    std::vector<int64_t> qres(N, 0);

    for (uint32_t k = 0; k < nz; ++k) {
        for (uint32_t j = 0; j < ny; ++j) {
            for (uint32_t i = 0; i < nx; ++i) {
                size_t id = idx3(i, j, k, nx, ny);
                double pred = 0.0;
                if (i > 0) pred += rec[idx3(i - 1, j, k, nx, ny)];
                if (j > 0) pred += rec[idx3(i, j - 1, k, nx, ny)];
                if (k > 0) pred += rec[idx3(i, j, k - 1, nx, ny)];
                if (i > 0 && j > 0) pred -= rec[idx3(i - 1, j - 1, k, nx, ny)];
                if (i > 0 && k > 0) pred -= rec[idx3(i - 1, j, k - 1, nx, ny)];
                if (j > 0 && k > 0) pred -= rec[idx3(i, j - 1, k - 1, nx, ny)];
                if (i > 0 && j > 0 && k > 0) pred += rec[idx3(i - 1, j - 1, k - 1, nx, ny)];
                int64_t qi = det_round((static_cast<double>(field[id]) - pred) / step);
                double rv = pred + static_cast<double>(qi) * step;
                rec[id] = rv;
                qres[id] = qi;
            }
        }
    }
    ByteWriter w;
    w.u32(nx); w.u32(ny); w.u32(nz); w.f64(step);
    encode_residual_stream(qres, nullptr, w);
    out.bytes = std::move(w.buf);
    out.rec.resize(N);
    for (size_t i = 0; i < N; ++i) out.rec[i] = static_cast<float>(rec[i]);
    return out;
}

// Baseline B: Unconstrained 3D hierarchical cubic/linear interpolation + rANS (SZ3/QoZ-style)
inline BaselineOut run_interp_rans(const std::vector<float>& field,
                                   uint32_t nx, uint32_t ny, uint32_t nz,
                                   double eps) {
    BaselineOut out;
    const size_t N = field.size();
    const double step = 2.0 * eps * (1.0 - 1e-6);
    std::vector<double> rec(N, 0.0);
    std::vector<int64_t> qres;
    qres.reserve(N);

    auto pred_1d_f = [](const std::vector<double>& a, size_t base, size_t step_el,
                        size_t pos, size_t stride, size_t dim) -> double {
        if (pos >= 3 * stride && pos + 3 * stride < dim) {
            return (-a[base + (pos - 3 * stride) * step_el] +
                    9.0 * a[base + (pos - stride) * step_el] +
                    9.0 * a[base + (pos + stride) * step_el] -
                    a[base + (pos + 3 * stride) * step_el]) * 0.0625;
        }
        if (pos + stride < dim) {
            return 0.5 * (a[base + (pos - stride) * step_el] + a[base + (pos + stride) * step_el]);
        }
        if (pos >= 3 * stride) {
            return 2.0 * a[base + (pos - stride) * step_el] - a[base + (pos - 3 * stride) * step_el];
        }
        return a[base + (pos - stride) * step_el];
    };

    size_t max_d = std::max({nx, ny, nz});
    size_t s0 = 1;
    while (s0 * 2 < max_d) s0 *= 2;

    for (size_t k = 0; k < nz; k += s0) {
        for (size_t j = 0; j < ny; j += s0) {
            for (size_t i = 0; i < nx; i += s0) {
                size_t id = idx3(i, j, k, nx, ny);
                int64_t qi = det_round(static_cast<double>(field[id]) / step);
                rec[id] = static_cast<double>(qi) * step;
                qres.push_back(qi);
            }
        }
    }
    for (size_t s = s0 / 2; s >= 1; s /= 2) {
        size_t s2 = s * 2;
        for (size_t j = 0; j < ny; j += s2) {
            for (size_t i = 0; i < nx; i += s2) {
                size_t base = j * nx + i;
                for (size_t k = s; k < nz; k += s2) {
                    double p = pred_1d_f(rec, base, static_cast<size_t>(nx) * ny, k, s, nz);
                    size_t id = base + k * nx * ny;
                    int64_t qi = det_round((static_cast<double>(field[id]) - p) / step);
                    rec[id] = p + static_cast<double>(qi) * step;
                    qres.push_back(qi);
                }
            }
        }
        for (size_t k = 0; k < nz; k += s) {
            for (size_t i = 0; i < nx; i += s2) {
                size_t base = k * ny * nx + i;
                for (size_t j = s; j < ny; j += s2) {
                    double p = pred_1d_f(rec, base, nx, j, s, ny);
                    size_t id = base + j * nx;
                    int64_t qi = det_round((static_cast<double>(field[id]) - p) / step);
                    rec[id] = p + static_cast<double>(qi) * step;
                    qres.push_back(qi);
                }
            }
        }
        for (size_t k = 0; k < nz; k += s) {
            for (size_t j = 0; j < ny; j += s) {
                size_t base = (k * ny + j) * nx;
                for (size_t i = s; i < nx; i += s2) {
                    double p = pred_1d_f(rec, base, 1, i, s, nx);
                    size_t id = base + i;
                    int64_t qi = det_round((static_cast<double>(field[id]) - p) / step);
                    rec[id] = p + static_cast<double>(qi) * step;
                    qres.push_back(qi);
                }
            }
        }
    }
    ByteWriter w;
    w.u32(nx); w.u32(ny); w.u32(nz); w.f64(step);
    encode_residual_stream(qres, nullptr, w);
    out.bytes = std::move(w.buf);
    out.rec.resize(N);
    for (size_t i = 0; i < N; ++i) out.rec[i] = static_cast<float>(rec[i]);
    return out;
}

// Baseline C1 (Scalar): Lorenzo + iterative projected Lagrange/QP box-mass + Linf repair
inline BaselineOut run_lorenzo_qp_repair_scalar(const std::vector<float>& field,
                                                uint32_t nx, uint32_t ny, uint32_t nz,
                                                uint32_t box, double eps, bool nonneg) {
    BaselineOut base = run_lorenzo_rans(field, nx, ny, nz, eps);
    const size_t N = field.size();
    std::vector<double> x(N);
    for (size_t i = 0; i < N; ++i) x[i] = static_cast<double>(base.rec[i]);

    const uint32_t bnx = nx / box, bny = ny / box, bnz = nz / box;
    const size_t bvol = static_cast<size_t>(box) * box * box;
    int max_iters = 0;

    for (uint32_t bk = 0; bk < bnz; ++bk) {
        for (uint32_t bj = 0; bj < bny; ++bj) {
            for (uint32_t bi = 0; bi < bnx; ++bi) {
                double ref_sum = 0.0;
                for (uint32_t dk = 0; dk < box; ++dk)
                    for (uint32_t dj = 0; dj < box; ++dj)
                        for (uint32_t di = 0; di < box; ++di)
                            ref_sum += static_cast<double>(field[idx3(bi * box + di, bj * box + dj, bk * box + dk, nx, ny)]);

                // Projected Lagrange-multiplier / Dykstra iterations on box sum + [lo, hi]
                int it = 0;
                for (; it < 24; ++it) {
                    double cur_sum = 0.0;
                    for (uint32_t dk = 0; dk < box; ++dk)
                        for (uint32_t dj = 0; dj < box; ++dj)
                            for (uint32_t di = 0; di < box; ++di)
                                cur_sum += x[idx3(bi * box + di, bj * box + dj, bk * box + dk, nx, ny)];
                    double defect = ref_sum - cur_sum;
                    if (std::fabs(defect) <= 1e-6 * eps) break;
                    double lam = defect / static_cast<double>(bvol);
                    for (uint32_t dk = 0; dk < box; ++dk) {
                        for (uint32_t dj = 0; dj < box; ++dj) {
                            for (uint32_t di = 0; di < box; ++di) {
                                size_t id = idx3(bi * box + di, bj * box + dj, bk * box + dk, nx, ny);
                                double orig = static_cast<double>(field[id]);
                                double lo = nonneg ? std::max(0.0, orig - eps) : (orig - eps);
                                double hi = orig + eps;
                                x[id] = std::clamp(x[id] + lam, lo, hi);
                            }
                        }
                    }
                }
                if (it > max_iters) max_iters = it;
            }
        }
    }

    // Encode quantized repair delta stream (step = eps / 16) so bitstream is self-contained.
    const double dstep = eps / 16.0;
    std::vector<int64_t> dres(N, 0);
    std::vector<float> rec_out(N);
    for (size_t i = 0; i < N; ++i) {
        int64_t qd = det_round((x[i] - static_cast<double>(base.rec[i])) / dstep);
        dres[i] = qd;
        rec_out[i] = static_cast<float>(static_cast<double>(base.rec[i]) + static_cast<double>(qd) * dstep);
    }
    ByteWriter w;
    w.bytes(base.bytes);
    w.f64(dstep);
    encode_residual_stream(dres, nullptr, w);

    BaselineOut out;
    out.bytes = std::move(w.buf);
    out.rec = std::move(rec_out);
    out.qp_iters = max_iters;
    return out;
}

// Baseline C2 (Vector): Lorenzo on (Fx,Fy,Fz) + iterative SOR Helmholtz divergence-cleaning + Linf clamp
struct VectorBaselineOut {
    size_t total_bytes = 0;
    StaggeredField rec;
    int sor_iters = 0;
};

inline VectorBaselineOut run_lorenzo_qp_repair_vector(const StaggeredField& fld, double eps) {
    BaselineOut bx = run_lorenzo_rans(fld.fx, fld.nx + 1, fld.ny, fld.nz, eps);
    BaselineOut by = run_lorenzo_rans(fld.fy, fld.nx, fld.ny + 1, fld.nz, eps);
    BaselineOut bz = run_lorenzo_rans(fld.fz, fld.nx, fld.ny, fld.nz + 1, eps);

    const uint32_t nx = fld.nx, ny = fld.ny, nz = fld.nz;
    std::vector<double> fx(bx.rec.begin(), bx.rec.end());
    std::vector<double> fy(by.rec.begin(), by.rec.end());
    std::vector<double> fz(bz.rec.begin(), bz.rec.end());
    std::vector<double> phi(static_cast<size_t>(nx) * ny * nz, 0.0);

    // 24 sweeps of alternating SOR Helmholtz projection + pointwise Linf box projection
    constexpr int kSweeps = 24;
    constexpr double kOmega = 1.5;
    for (int it = 0; it < kSweeps; ++it) {
        // Compute divergence and 2 SOR pressure-Poisson passes
        for (int p = 0; p < 2; ++p) {
            for (uint32_t k = 0; k < nz; ++k) {
                for (uint32_t j = 0; j < ny; ++j) {
                    for (uint32_t i = 0; i < nx; ++i) {
                        double div = (fx[idx3(i + 1, j, k, nx + 1, ny)] - fx[idx3(i, j, k, nx + 1, ny)]) +
                                     (fy[idx3(i, j + 1, k, nx, ny + 1)] - fy[idx3(i, j, k, nx, ny + 1)]) +
                                     (fz[idx3(i, j, k + 1, nx, ny)] - fz[idx3(i, j, k, nx, ny)]);
                        double nb = 0.0;
                        int deg = 0;
                        if (i > 0)      { nb += phi[idx3(i - 1, j, k, nx, ny)]; ++deg; }
                        if (i + 1 < nx) { nb += phi[idx3(i + 1, j, k, nx, ny)]; ++deg; }
                        if (j > 0)      { nb += phi[idx3(i, j - 1, k, nx, ny)]; ++deg; }
                        if (j + 1 < ny) { nb += phi[idx3(i, j + 1, k, nx, ny)]; ++deg; }
                        if (k > 0)      { nb += phi[idx3(i, j, k - 1, nx, ny)]; ++deg; }
                        if (k + 1 < nz) { nb += phi[idx3(i, j, k + 1, nx, ny)]; ++deg; }
                        double target = (nb - div) / static_cast<double>(deg);
                        size_t cid = idx3(i, j, k, nx, ny);
                        phi[cid] = (1.0 - kOmega) * phi[cid] + kOmega * target;
                    }
                }
            }
        }
        // Apply gradient correction to interior faces and clamp to [F - eps, F + eps]
        for (uint32_t k = 0; k < nz; ++k)
            for (uint32_t j = 0; j < ny; ++j)
                for (uint32_t i = 1; i < nx; ++i) {
                    size_t id = idx3(i, j, k, nx + 1, ny);
                    double v = fx[id] + (phi[idx3(i, j, k, nx, ny)] - phi[idx3(i - 1, j, k, nx, ny)]);
                    double o = static_cast<double>(fld.fx[id]);
                    fx[id] = std::clamp(v, o - eps, o + eps);
                }
        for (uint32_t k = 0; k < nz; ++k)
            for (uint32_t j = 1; j < ny; ++j)
                for (uint32_t i = 0; i < nx; ++i) {
                    size_t id = idx3(i, j, k, nx, ny + 1);
                    double v = fy[id] + (phi[idx3(i, j, k, nx, ny)] - phi[idx3(i, j - 1, k, nx, ny)]);
                    double o = static_cast<double>(fld.fy[id]);
                    fy[id] = std::clamp(v, o - eps, o + eps);
                }
        for (uint32_t k = 1; k < nz; ++k)
            for (uint32_t j = 0; j < ny; ++j)
                for (uint32_t i = 0; i < nx; ++i) {
                    size_t id = idx3(i, j, k, nx, ny);
                    double v = fz[id] + (phi[idx3(i, j, k, nx, ny)] - phi[idx3(i, j, k - 1, nx, ny)]);
                    double o = static_cast<double>(fld.fz[id]);
                    fz[id] = std::clamp(v, o - eps, o + eps);
                }
        std::fill(phi.begin(), phi.end(), 0.0);
    }

    const double dstep = eps / 16.0;
    auto enc_delta = [&](const std::vector<double>& rep, const std::vector<float>& base,
                         std::vector<float>& out_f) -> size_t {
        std::vector<int64_t> dr(rep.size());
        out_f.resize(rep.size());
        for (size_t i = 0; i < rep.size(); ++i) {
            int64_t qd = det_round((rep[i] - static_cast<double>(base[i])) / dstep);
            dr[i] = qd;
            out_f[i] = static_cast<float>(static_cast<double>(base[i]) + static_cast<double>(qd) * dstep);
        }
        ByteWriter w;
        encode_residual_stream(dr, nullptr, w);
        return w.buf.size();
    };

    VectorBaselineOut out;
    out.rec.nx = nx; out.rec.ny = ny; out.rec.nz = nz;
    size_t dx = enc_delta(fx, bx.rec, out.rec.fx);
    size_t dy = enc_delta(fy, by.rec, out.rec.fy);
    size_t dz = enc_delta(fz, bz.rec, out.rec.fz);
    out.total_bytes = bx.bytes.size() + by.bytes.size() + bz.bytes.size() + dx + dy + dz;
    out.sor_iters = kSweeps;
    return out;
}

} // namespace conszip
