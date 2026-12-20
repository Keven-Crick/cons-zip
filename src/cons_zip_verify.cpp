// cons-zip: Hash-disjoint clean-room standalone verifier (ISO C++20).
// Zero shared codec headers with cons_zip.hpp. Independently checks chunk CRC32,
// header invariants, exact integer global/box/ancestor sums, exact positivity,
// exact staggered-grid integer div_h F == 0, and strict pointwise Linf <= eps.
// Author: Keven Crick. Internal research artifact.

#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

namespace {

constexpr uint32_t kMagicScalar = 0x535A4331u;
constexpr uint32_t kMagicCurl   = 0x435A4331u;

uint32_t clean_crc32(const uint8_t* p, size_t n) {
    uint32_t c = 0xFFFFFFFFu;
    for (size_t i = 0; i < n; ++i) {
        c ^= static_cast<uint32_t>(p[i]);
        for (int b = 0; b < 8; ++b) {
            c = (c & 1u) ? ((c >> 1) ^ 0xEDB88320u) : (c >> 1);
        }
    }
    return ~c;
}

template <typename T>
bool read_pod(std::ifstream& f, T& out) {
    return static_cast<bool>(f.read(reinterpret_cast<char*>(&out), sizeof(T)));
}

template <typename T>
bool read_vec(std::ifstream& f, size_t n, std::vector<T>& out) {
    out.resize(n);
    if (n == 0) return true;
    return static_cast<bool>(f.read(reinterpret_cast<char*>(out.data()),
                                    static_cast<std::streamsize>(n * sizeof(T))));
}

uint32_t le_u32(const uint8_t* p) {
    return static_cast<uint32_t>(p[0]) |
           (static_cast<uint32_t>(p[1]) << 8) |
           (static_cast<uint32_t>(p[2]) << 16) |
           (static_cast<uint32_t>(p[3]) << 24);
}

uint64_t le_u64(const uint8_t* p) {
    uint64_t u = 0;
    for (int i = 0; i < 8; ++i) u |= static_cast<uint64_t>(p[i]) << (8 * i);
    return u;
}

double le_f64(const uint8_t* p) {
    uint64_t u = le_u64(p);
    double d = 0.0;
    std::memcpy(&d, &u, 8);
    return d;
}

size_t idx3(size_t i, size_t j, size_t k, size_t nx, size_t ny) {
    return (k * ny + j) * nx + i;
}

int verify_scalar(std::ifstream& f) {
    uint32_t nx = 0, ny = 0, nz = 0, box = 0;
    uint8_t nonneg = 0;
    double delta = 0.0, eps = 0.0;
    uint64_t chunk_len = 0;
    if (!read_pod(f, nx) || !read_pod(f, ny) || !read_pod(f, nz) ||
        !read_pod(f, box) || !read_pod(f, nonneg) ||
        !read_pod(f, delta) || !read_pod(f, eps) || !read_pod(f, chunk_len)) {
        std::cerr << "FAIL:scalar_packet_truncated\n";
        return 2;
    }
    const size_t N = static_cast<size_t>(nx) * ny * nz;
    if (box == 0 || (nx % box) != 0 || (ny % box) != 0 || (nz % box) != 0) {
        std::cerr << "FAIL:scalar_bad_box\n";
        return 2;
    }
    const uint32_t bnx = nx / box, bny = ny / box, bnz = nz / box;
    const size_t NB = static_cast<size_t>(bnx) * bny * bnz;

    std::vector<uint8_t> chunk;
    std::vector<float> raw;
    std::vector<int64_t> q_rec, box_ref, box_hdr;
    if (!read_vec(f, static_cast<size_t>(chunk_len), chunk) ||
        !read_vec(f, N, raw) ||
        !read_vec(f, N, q_rec) ||
        !read_vec(f, NB, box_ref) ||
        !read_vec(f, NB, box_hdr)) {
        std::cerr << "FAIL:scalar_arrays_truncated\n";
        return 2;
    }

    // Header layout: magic(4) nx(4) ny(4) nz(4) box(4) nonneg(1)
    // delta(8) eps(8) global_sum(8) step_coarse(8) step_leaf(8) crc(4) = 65 bytes
    if (chunk.size() < 65) {
        std::cerr << "FAIL:scalar_chunk_too_short\n";
        return 3;
    }
    if (le_u32(chunk.data()) != kMagicScalar) {
        std::cerr << "FAIL:scalar_bad_magic\n";
        return 3;
    }
    if (le_u32(chunk.data() + 4) != nx || le_u32(chunk.data() + 8) != ny ||
        le_u32(chunk.data() + 12) != nz || le_u32(chunk.data() + 16) != box ||
        chunk[20] != nonneg) {
        std::cerr << "FAIL:scalar_header_dims_mismatch\n";
        return 3;
    }
    double hdr_delta = le_f64(chunk.data() + 21);
    double hdr_eps = le_f64(chunk.data() + 29);
    int64_t hdr_gsum = static_cast<int64_t>(le_u64(chunk.data() + 37));
    uint32_t hdr_crc = le_u32(chunk.data() + 61);
    if (hdr_delta != delta || hdr_eps != eps) {
        std::cerr << "FAIL:scalar_header_scale_mismatch\n";
        return 3;
    }
    uint32_t got_crc = clean_crc32(chunk.data() + 65, chunk.size() - 65);
    if (got_crc != hdr_crc) {
        std::cerr << "FAIL:scalar_crc_mismatch\n";
        return 4;
    }

    // Pointwise Linf <= eps and optional nonneg
    double max_err = 0.0;
    for (size_t i = 0; i < N; ++i) {
        if (nonneg && q_rec[i] < 0) {
            std::cerr << "FAIL:scalar_nonneg_violated idx=" << i << " q=" << q_rec[i] << "\n";
            return 5;
        }
        float fr = static_cast<float>(delta * static_cast<double>(q_rec[i]));
        double err = std::fabs(static_cast<double>(fr) - static_cast<double>(raw[i]));
        if (err > max_err) max_err = err;
        if (err > eps) {
            std::cerr << "FAIL:scalar_linf_violated idx=" << i << " err=" << err << " eps=" << eps << "\n";
            return 6;
        }
    }

    // Exact box sums, ancestor sums, and global sum over Z
    int64_t total_q = 0;
    for (uint32_t bk = 0; bk < bnz; ++bk) {
        for (uint32_t bj = 0; bj < bny; ++bj) {
            for (uint32_t bi = 0; bi < bnx; ++bi) {
                int64_t bsum = 0;
                for (uint32_t dk = 0; dk < box; ++dk)
                    for (uint32_t dj = 0; dj < box; ++dj)
                        for (uint32_t di = 0; di < box; ++di)
                            bsum += q_rec[idx3(bi * box + di, bj * box + dj, bk * box + dk, nx, ny)];
                size_t bid = idx3(bi, bj, bk, bnx, bny);
                if (bsum != box_ref[bid] || bsum != box_hdr[bid]) {
                    std::cerr << "FAIL:scalar_box_sum_drift bid=" << bid
                              << " got=" << bsum << " ref=" << box_ref[bid]
                              << " hdr=" << box_hdr[bid] << "\n";
                    return 7;
                }
                total_q += bsum;
            }
        }
    }
    if (total_q != hdr_gsum) {
        std::cerr << "FAIL:scalar_global_sum_drift got=" << total_q << " hdr=" << hdr_gsum << "\n";
        return 8;
    }

    // Verify 2x2x2 super-box ancestor sums match identically
    if ((bnx % 2) == 0 && (bny % 2) == 0 && (bnz % 2) == 0) {
        for (uint32_t sk = 0; sk < bnz / 2; ++sk) {
            for (uint32_t sj = 0; sj < bny / 2; ++sj) {
                for (uint32_t si = 0; si < bnx / 2; ++si) {
                    int64_t sup_q = 0, sup_h = 0;
                    for (uint32_t dk = 0; dk < 2; ++dk)
                        for (uint32_t dj = 0; dj < 2; ++dj)
                            for (uint32_t di = 0; di < 2; ++di) {
                                size_t bid = idx3(si * 2 + di, sj * 2 + dj, sk * 2 + dk, bnx, bny);
                                sup_h += box_hdr[bid];
                                for (uint32_t ck = 0; ck < box; ++ck)
                                    for (uint32_t cj = 0; cj < box; ++cj)
                                        for (uint32_t ci = 0; ci < box; ++ci)
                                            sup_q += q_rec[idx3((si * 2 + di) * box + ci,
                                                                (sj * 2 + dj) * box + cj,
                                                                (sk * 2 + dk) * box + ck, nx, ny)];
                            }
                    if (sup_q != sup_h) {
                        std::cerr << "FAIL:scalar_ancestor_sum_drift\n";
                        return 9;
                    }
                }
            }
        }
    }

    std::cout << "OK scalar max_linf=" << max_err << " global_sum=" << total_q << "\n";
    return 0;
}

int verify_curl(std::ifstream& f) {
    uint32_t nx = 0, ny = 0, nz = 0;
    double delta_a = 0.0, eps = 0.0;
    uint64_t chunk_len = 0;
    if (!read_pod(f, nx) || !read_pod(f, ny) || !read_pod(f, nz) ||
        !read_pod(f, delta_a) || !read_pod(f, eps) || !read_pod(f, chunk_len)) {
        std::cerr << "FAIL:curl_packet_truncated\n";
        return 2;
    }
    const size_t nfx = static_cast<size_t>(nx + 1) * ny * nz;
    const size_t nfy = static_cast<size_t>(nx) * (ny + 1) * nz;
    const size_t nfz = static_cast<size_t>(nx) * ny * (nz + 1);

    std::vector<uint8_t> chunk;
    std::vector<float> rx, ry, rz;
    std::vector<int64_t> ix, iy, iz;
    if (!read_vec(f, static_cast<size_t>(chunk_len), chunk) ||
        !read_vec(f, nfx, rx) || !read_vec(f, nfy, ry) || !read_vec(f, nfz, rz) ||
        !read_vec(f, nfx, ix) || !read_vec(f, nfy, iy) || !read_vec(f, nfz, iz)) {
        std::cerr << "FAIL:curl_arrays_truncated\n";
        return 2;
    }

    // Header layout: magic(4) nx(4) ny(4) nz(4) delta_a(8) eps(8) cx(8) cy(8) cz(8) crc(4) = 60 bytes
    if (chunk.size() < 60) {
        std::cerr << "FAIL:curl_chunk_too_short\n";
        return 3;
    }
    if (le_u32(chunk.data()) != kMagicCurl) {
        std::cerr << "FAIL:curl_bad_magic\n";
        return 3;
    }
    if (le_u32(chunk.data() + 4) != nx || le_u32(chunk.data() + 8) != ny ||
        le_u32(chunk.data() + 12) != nz) {
        std::cerr << "FAIL:curl_header_dims_mismatch\n";
        return 3;
    }
    if (le_f64(chunk.data() + 16) != delta_a || le_f64(chunk.data() + 24) != eps) {
        std::cerr << "FAIL:curl_header_scale_mismatch\n";
        return 3;
    }
    uint32_t hdr_crc = le_u32(chunk.data() + 56);
    if (clean_crc32(chunk.data() + 60, chunk.size() - 60) != hdr_crc) {
        std::cerr << "FAIL:curl_crc_mismatch\n";
        return 4;
    }

    // Pointwise Linf <= eps on all three staggered face arrays
    double max_err = 0.0;
    auto check_arr = [&](const std::vector<float>& raw, const std::vector<int64_t>& qv, const char* tag) -> bool {
        for (size_t i = 0; i < raw.size(); ++i) {
            float fr = static_cast<float>(delta_a * static_cast<double>(qv[i]));
            double err = std::fabs(static_cast<double>(fr) - static_cast<double>(raw[i]));
            if (err > max_err) max_err = err;
            if (err > eps) {
                std::cerr << "FAIL:curl_linf_violated_" << tag << " idx=" << i
                          << " err=" << err << " eps=" << eps << "\n";
                return false;
            }
        }
        return true;
    };
    if (!check_arr(rx, ix, "fx") || !check_arr(ry, iy, "fy") || !check_arr(rz, iz, "fz")) {
        return 6;
    }

    // Exact integer discrete divergence div_h F == 0 on EVERY cell
    size_t nonzero_div_cells = 0;
    for (uint32_t k = 0; k < nz; ++k) {
        for (uint32_t j = 0; j < ny; ++j) {
            for (uint32_t i = 0; i < nx; ++i) {
                int64_t dfx = ix[idx3(i + 1, j, k, nx + 1, ny)] - ix[idx3(i, j, k, nx + 1, ny)];
                int64_t dfy = iy[idx3(i, j + 1, k, nx, ny + 1)] - iy[idx3(i, j, k, nx, ny + 1)];
                int64_t dfz = iz[idx3(i, j, k + 1, nx, ny)] - iz[idx3(i, j, k, nx, ny)];
                if (dfx + dfy + dfz != 0) {
                    ++nonzero_div_cells;
                }
            }
        }
    }
    if (nonzero_div_cells != 0) {
        std::cerr << "FAIL:curl_nonzero_div cells=" << nonzero_div_cells << "\n";
        return 7;
    }

    std::cout << "OK curl max_linf=" << max_err << " nonzero_div=0\n";
    return 0;
}

} // namespace

int main(int argc, char** argv) {
    if (argc != 2) {
        std::cerr << "usage: cons_zip_verify <packet.bin>\n";
        return 2;
    }
    std::ifstream f(argv[1], std::ios::binary);
    if (!f) {
        std::cerr << "FAIL:cannot_open_packet\n";
        return 2;
    }
    uint8_t kind = 0;
    if (!read_pod(f, kind)) {
        std::cerr << "FAIL:empty_packet\n";
        return 2;
    }
    if (kind == 1) return verify_scalar(f);
    if (kind == 2) return verify_curl(f);
    std::cerr << "FAIL:unknown_kind\n";
    return 2;
}
