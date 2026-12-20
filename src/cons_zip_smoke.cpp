// cons-zip: Compiled falsifier and smoke driver (ISO C++20).
// Runs selftest (unit checks + 4 planted tamper mutants) and smoke (4 deterministic
// 64^3 physical fields x 3 tolerances against unconstrained Lorenzo/Interp and
// post-hoc Lagrange/QP/SOR repair baselines), invoking the hash-disjoint standalone
// verifier cons_zip_verify on every decoded artifact.
// Author: Keven Crick. Internal research artifact.

#include "cons_zip.hpp"

#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <sys/wait.h>
#include <unistd.h>
#include <vector>

namespace {

using Clock = std::chrono::steady_clock;

double elapsed_ms(Clock::time_point t0, Clock::time_point t1) {
    return std::chrono::duration<double, std::milli>(t1 - t0).count();
}

template <typename T>
void write_pod(std::ofstream& f, const T& v) {
    f.write(reinterpret_cast<const char*>(&v), sizeof(T));
}

template <typename T>
void write_vec(std::ofstream& f, const std::vector<T>& v) {
    if (!v.empty()) {
        f.write(reinterpret_cast<const char*>(v.data()),
                static_cast<std::streamsize>(v.size() * sizeof(T)));
    }
}

int invoke_verifier(const std::string& verifier_bin, const std::string& pkt_path) {
    pid_t pid = fork();
    if (pid < 0) return -1;
    if (pid == 0) {
        // Redirect child stdout/stderr to /dev/null to keep JSONL stdout clean.
        FILE* devnull = std::fopen("/dev/null", "w");
        if (devnull) {
            dup2(fileno(devnull), STDOUT_FILENO);
            dup2(fileno(devnull), STDERR_FILENO);
            std::fclose(devnull);
        }
        char* const args[] = {
            const_cast<char*>(verifier_bin.c_str()),
            const_cast<char*>(pkt_path.c_str()),
            nullptr
        };
        execv(verifier_bin.c_str(), args);
        _exit(127);
    }
    int status = 0;
    if (waitpid(pid, &status, 0) < 0) return -1;
    if (WIFEXITED(status)) return WEXITSTATUS(status);
    return -2;
}

bool write_scalar_packet(const std::string& path,
                         uint32_t nx, uint32_t ny, uint32_t nz,
                         uint32_t box, uint8_t nonneg,
                         double delta, double eps,
                         const std::vector<uint8_t>& chunk,
                         const std::vector<float>& raw,
                         const std::vector<int64_t>& q_rec,
                         const std::vector<int64_t>& box_ref,
                         const std::vector<int64_t>& box_hdr) {
    std::ofstream f(path, std::ios::binary | std::ios::trunc);
    if (!f) return false;
    uint8_t kind = 1;
    uint64_t clen = chunk.size();
    write_pod(f, kind);
    write_pod(f, nx); write_pod(f, ny); write_pod(f, nz);
    write_pod(f, box); write_pod(f, nonneg);
    write_pod(f, delta); write_pod(f, eps); write_pod(f, clen);
    write_vec(f, chunk);
    write_vec(f, raw);
    write_vec(f, q_rec);
    write_vec(f, box_ref);
    write_vec(f, box_hdr);
    return static_cast<bool>(f);
}

bool write_curl_packet(const std::string& path,
                       uint32_t nx, uint32_t ny, uint32_t nz,
                       double delta_a, double eps,
                       const std::vector<uint8_t>& chunk,
                       const conszip::StaggeredField& raw,
                       const std::vector<int64_t>& ix,
                       const std::vector<int64_t>& iy,
                       const std::vector<int64_t>& iz) {
    std::ofstream f(path, std::ios::binary | std::ios::trunc);
    if (!f) return false;
    uint8_t kind = 2;
    uint64_t clen = chunk.size();
    write_pod(f, kind);
    write_pod(f, nx); write_pod(f, ny); write_pod(f, nz);
    write_pod(f, delta_a); write_pod(f, eps); write_pod(f, clen);
    write_vec(f, chunk);
    write_vec(f, raw.fx); write_vec(f, raw.fy); write_vec(f, raw.fz);
    write_vec(f, ix); write_vec(f, iy); write_vec(f, iz);
    return static_cast<bool>(f);
}

// ---------------------------------------------------------------------------
// Deterministic cross-ISA-identical physical PDE field generators (no libm!)
// ---------------------------------------------------------------------------

uint64_t splitmix64(uint64_t& s) {
    uint64_t z = (s += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}

std::vector<float> gen_atm_smooth(uint32_t nx, uint32_t ny, uint32_t nz) {
    constexpr double kTwoPi = 6.283185307179586476925286766559005768;
    std::vector<float> out(static_cast<size_t>(nx) * ny * nz);
    for (uint32_t k = 0; k < nz; ++k) {
        double z = static_cast<double>(k) / static_cast<double>(nz);
        for (uint32_t j = 0; j < ny; ++j) {
            double y = static_cast<double>(j) / static_cast<double>(ny);
            for (uint32_t i = 0; i < nx; ++i) {
                double x = static_cast<double>(i) / static_cast<double>(nx);
                double dx = x - 0.37, dy = y - 0.61, dz = z - 0.45;
                double r2 = dx * dx + dy * dy + dz * dz;
                double t = 265.0 - 38.0 * z
                         + 14.0 * conszip::det_sin(kTwoPi * x) * conszip::det_cos(kTwoPi * y)
                         + 7.5 * conszip::det_cos(kTwoPi * (2.0 * x - y + z))
                         + 4.2 * conszip::det_sin(kTwoPi * (x + 2.0 * y - 1.5 * z))
                         + 12.0 * conszip::det_exp_neg(18.0 * r2);
                out[conszip::idx3(i, j, k, nx, ny)] = static_cast<float>(t);
            }
        }
    }
    return out;
}

std::vector<float> gen_shock_density(uint32_t nx, uint32_t ny, uint32_t nz) {
    constexpr double kTwoPi = 6.283185307179586476925286766559005768;
    std::vector<float> out(static_cast<size_t>(nx) * ny * nz);
    for (uint32_t k = 0; k < nz; ++k) {
        double z = static_cast<double>(k) / static_cast<double>(nz);
        for (uint32_t j = 0; j < ny; ++j) {
            double y = static_cast<double>(j) / static_cast<double>(ny);
            for (uint32_t i = 0; i < nx; ++i) {
                double x = static_cast<double>(i) / static_cast<double>(nx);
                double dx = x - 0.5, dy = y - 0.5, dz = z - 0.5;
                double r = std::sqrt(dx * dx + dy * dy + dz * dz);
                double val = 0.0;
                if (r < 0.14) {
                    // Exact zero vacuum cavity (exercises nonneg exact-zero path)
                    val = 0.0;
                } else {
                    double sh = r - 0.30;
                    double shell = 9.5 * conszip::det_exp_neg(140.0 * sh * sh);
                    double bg = 0.45 + 0.25 * (1.0 + conszip::det_sin(kTwoPi * x) * conszip::det_sin(kTwoPi * y))
                              + 0.15 * conszip::det_cos(kTwoPi * z);
                    val = std::max(0.0, bg + shell);
                }
                out[conszip::idx3(i, j, k, nx, ny)] = static_cast<float>(val);
            }
        }
    }
    return out;
}

// Staggered 3D exact divergence-free MHD / incompressible vortex field via F = curl_h(A_true).
// If exact_dyadic == true, A_true is quantized to 2^-18 so float(curl_h) has exact 0.0 FP32 divergence;
// if false, tests realistic FP32-rounded MAC-grid divergence (~1e-7).
conszip::StaggeredField gen_vortex_mhd(uint32_t nx, uint32_t ny, uint32_t nz, bool exact_dyadic) {
    constexpr double kTwoPi = 6.283185307179586476925286766559005768;
    const size_t ax_nx = nx, ax_ny = ny + 1, ax_nz = nz + 1;
    const size_t ay_nx = nx + 1, ay_ny = ny, ay_nz = nz + 1;
    const size_t az_nx = nx + 1, az_ny = ny + 1, az_nz = nz;

    auto snap = [&](double v) -> double {
        if (!exact_dyadic) return v;
        constexpr double kScale = 262144.0; // 2^18
        return static_cast<double>(conszip::det_round(v * kScale)) / kScale;
    };

    std::vector<double> ax(ax_nx * ax_ny * ax_nz, 0.0);
    std::vector<double> ay(ay_nx * ay_ny * ay_nz, 0.0);
    std::vector<double> az(az_nx * az_ny * az_nz, 0.0);

    for (uint32_t k = 0; k <= nz; ++k) {
        double z = static_cast<double>(k) / static_cast<double>(nz);
        for (uint32_t j = 0; j <= ny; ++j) {
            double y = static_cast<double>(j) / static_cast<double>(ny);
            for (uint32_t i = 0; i < nx; ++i) {
                double x = (static_cast<double>(i) + 0.5) / static_cast<double>(nx);
                double r2 = (x - 0.5) * (x - 0.5) + (y - 0.5) * (y - 0.5) + (z - 0.5) * (z - 0.5);
                double v = 0.85 * conszip::det_sin(kTwoPi * y) * conszip::det_cos(kTwoPi * z)
                         + 0.35 * conszip::det_cos(kTwoPi * (x + y - z))
                         + 0.60 * conszip::det_exp_neg(14.0 * r2) * conszip::det_sin(kTwoPi * z);
                ax[conszip::idx3(i, j, k, ax_nx, ax_ny)] = snap(v);
            }
        }
    }
    for (uint32_t k = 0; k <= nz; ++k) {
        double z = static_cast<double>(k) / static_cast<double>(nz);
        for (uint32_t j = 0; j < ny; ++j) {
            double y = (static_cast<double>(j) + 0.5) / static_cast<double>(ny);
            for (uint32_t i = 0; i <= nx; ++i) {
                double x = static_cast<double>(i) / static_cast<double>(nx);
                double r2 = (x - 0.4) * (x - 0.4) + (y - 0.6) * (y - 0.6) + (z - 0.5) * (z - 0.5);
                double v = 0.75 * conszip::det_sin(kTwoPi * z) * conszip::det_cos(kTwoPi * x)
                         - 0.30 * conszip::det_sin(kTwoPi * (x - y + 2.0 * z))
                         + 0.55 * conszip::det_exp_neg(12.0 * r2) * conszip::det_cos(kTwoPi * x);
                ay[conszip::idx3(i, j, k, ay_nx, ay_ny)] = snap(v);
            }
        }
    }
    for (uint32_t k = 0; k < nz; ++k) {
        double z = (static_cast<double>(k) + 0.5) / static_cast<double>(nz);
        for (uint32_t j = 0; j <= ny; ++j) {
            double y = static_cast<double>(j) / static_cast<double>(ny);
            for (uint32_t i = 0; i <= nx; ++i) {
                double x = static_cast<double>(i) / static_cast<double>(nx);
                double v = 0.65 * conszip::det_sin(kTwoPi * x) * conszip::det_cos(kTwoPi * y)
                         + 0.25 * conszip::det_cos(kTwoPi * (2.0 * x + y + z));
                az[conszip::idx3(i, j, k, az_nx, az_ny)] = snap(v);
            }
        }
    }

    conszip::StaggeredField fld;
    fld.nx = nx; fld.ny = ny; fld.nz = nz;
    fld.fx.resize(static_cast<size_t>(nx + 1) * ny * nz);
    fld.fy.resize(static_cast<size_t>(nx) * (ny + 1) * nz);
    fld.fz.resize(static_cast<size_t>(nx) * ny * (nz + 1));

    // Constant background guide field (div_h == 0) + exact discrete curl_h(A)
    constexpr double kBx0 = 0.25, kBy0 = -0.125, kBz0 = 0.5;
    for (uint32_t k = 0; k < nz; ++k)
        for (uint32_t j = 0; j < ny; ++j)
            for (uint32_t i = 0; i <= nx; ++i) {
                double c = (az[conszip::idx3(i, j + 1, k, az_nx, az_ny)] - az[conszip::idx3(i, j, k, az_nx, az_ny)])
                         - (ay[conszip::idx3(i, j, k + 1, ay_nx, ay_ny)] - ay[conszip::idx3(i, j, k, ay_nx, ay_ny)]);
                fld.fx[conszip::idx3(i, j, k, nx + 1, ny)] = static_cast<float>(c + kBx0);
            }
    for (uint32_t k = 0; k < nz; ++k)
        for (uint32_t j = 0; j <= ny; ++j)
            for (uint32_t i = 0; i < nx; ++i) {
                double c = (ax[conszip::idx3(i, j, k + 1, ax_nx, ax_ny)] - ax[conszip::idx3(i, j, k, ax_nx, ax_ny)])
                         - (az[conszip::idx3(i + 1, j, k, az_nx, az_ny)] - az[conszip::idx3(i, j, k, az_nx, az_ny)]);
                fld.fy[conszip::idx3(i, j, k, nx, ny + 1)] = static_cast<float>(c + kBy0);
            }
    for (uint32_t k = 0; k <= nz; ++k)
        for (uint32_t j = 0; j < ny; ++j)
            for (uint32_t i = 0; i < nx; ++i) {
                double c = (ay[conszip::idx3(i + 1, j, k, ay_nx, ay_ny)] - ay[conszip::idx3(i, j, k, ay_nx, ay_ny)])
                         - (ax[conszip::idx3(i, j + 1, k, ax_nx, ax_ny)] - ax[conszip::idx3(i, j, k, ax_nx, ax_ny)]);
                fld.fz[conszip::idx3(i, j, k, nx, ny)] = static_cast<float>(c + kBz0);
            }
    return fld;
}

std::vector<float> gen_white_noise(uint32_t nx, uint32_t ny, uint32_t nz) {
    uint64_t seed = 0x5733434F4E535A50ULL;
    std::vector<float> out(static_cast<size_t>(nx) * ny * nz);
    for (float& v : out) {
        uint64_t r = splitmix64(seed);
        double u = static_cast<double>(r >> 11) * (1.0 / 9007199254740992.0); // [0, 1)
        v = static_cast<float>(2.0 * u - 1.0);
    }
    return out;
}

double scalar_range(const std::vector<float>& v) {
    double lo = v[0], hi = v[0];
    for (float x : v) {
        if (x < lo) lo = x;
        if (x > hi) hi = x;
    }
    return hi - lo;
}

double staggered_range(const conszip::StaggeredField& f) {
    double lo = f.fx[0], hi = f.fx[0];
    auto scan = [&](const std::vector<float>& v) {
        for (float x : v) {
            if (x < lo) lo = x;
            if (x > hi) hi = x;
        }
    };
    scan(f.fx); scan(f.fy); scan(f.fz);
    return hi - lo;
}

struct ScalarMetrics {
    double max_linf = 0.0;
    double global_mass_drift_f64 = 0.0;
    double max_box_mass_drift_f64 = 0.0;
    size_t neg_count = 0;
};

ScalarMetrics measure_scalar(const std::vector<float>& ref, const std::vector<float>& rec,
                             uint32_t nx, uint32_t ny, uint32_t nz, uint32_t box) {
    ScalarMetrics m;
    double ref_g = 0.0, rec_g = 0.0;
    for (size_t i = 0; i < ref.size(); ++i) {
        double e = std::fabs(static_cast<double>(rec[i]) - static_cast<double>(ref[i]));
        if (e > m.max_linf) m.max_linf = e;
        if (rec[i] < 0.0f) ++m.neg_count;
        ref_g += static_cast<double>(ref[i]);
        rec_g += static_cast<double>(rec[i]);
    }
    m.global_mass_drift_f64 = std::fabs(rec_g - ref_g);

    uint32_t bnx = nx / box, bny = ny / box, bnz = nz / box;
    for (uint32_t bk = 0; bk < bnz; ++bk)
        for (uint32_t bj = 0; bj < bny; ++bj)
            for (uint32_t bi = 0; bi < bnx; ++bi) {
                double s0 = 0.0, s1 = 0.0;
                for (uint32_t dk = 0; dk < box; ++dk)
                    for (uint32_t dj = 0; dj < box; ++dj)
                        for (uint32_t di = 0; di < box; ++di) {
                            size_t id = conszip::idx3(bi * box + di, bj * box + dj, bk * box + dk, nx, ny);
                            s0 += static_cast<double>(ref[id]);
                            s1 += static_cast<double>(rec[id]);
                        }
                m.max_box_mass_drift_f64 = std::max(m.max_box_mass_drift_f64, std::fabs(s1 - s0));
            }
    return m;
}

struct CurlMetrics {
    double max_linf = 0.0;
    double max_div_f64 = 0.0;
    int64_t max_div_int = 0;
};

CurlMetrics measure_curl(const conszip::StaggeredField& ref,
                         const conszip::StaggeredField& rec,
                         const std::vector<int64_t>* ix,
                         const std::vector<int64_t>* iy,
                         const std::vector<int64_t>* iz) {
    CurlMetrics m;
    auto scan = [&](const std::vector<float>& a, const std::vector<float>& b) {
        for (size_t i = 0; i < a.size(); ++i) {
            double e = std::fabs(static_cast<double>(b[i]) - static_cast<double>(a[i]));
            if (e > m.max_linf) m.max_linf = e;
        }
    };
    scan(ref.fx, rec.fx); scan(ref.fy, rec.fy); scan(ref.fz, rec.fz);

    const uint32_t nx = ref.nx, ny = ref.ny, nz = ref.nz;
    for (uint32_t k = 0; k < nz; ++k) {
        for (uint32_t j = 0; j < ny; ++j) {
            for (uint32_t i = 0; i < nx; ++i) {
                double dfx = static_cast<double>(rec.fx[conszip::idx3(i + 1, j, k, nx + 1, ny)]) -
                             static_cast<double>(rec.fx[conszip::idx3(i, j, k, nx + 1, ny)]);
                double dfy = static_cast<double>(rec.fy[conszip::idx3(i, j + 1, k, nx, ny + 1)]) -
                             static_cast<double>(rec.fy[conszip::idx3(i, j, k, nx, ny + 1)]);
                double dfz = static_cast<double>(rec.fz[conszip::idx3(i, j, k + 1, nx, ny)]) -
                             static_cast<double>(rec.fz[conszip::idx3(i, j, k, nx, ny)]);
                m.max_div_f64 = std::max(m.max_div_f64, std::fabs(dfx + dfy + dfz));
                if (ix && iy && iz) {
                    int64_t idiv = ((*ix)[conszip::idx3(i + 1, j, k, nx + 1, ny)] - (*ix)[conszip::idx3(i, j, k, nx + 1, ny)]) +
                                   ((*iy)[conszip::idx3(i, j + 1, k, nx, ny + 1)] - (*iy)[conszip::idx3(i, j, k, nx, ny + 1)]) +
                                   ((*iz)[conszip::idx3(i, j, k + 1, nx, ny)] - (*iz)[conszip::idx3(i, j, k, nx, ny)]);
                    int64_t aidiv = (idiv >= 0) ? idiv : -idiv;
                    if (aidiv > m.max_div_int) m.max_div_int = aidiv;
                }
            }
        }
    }
    return m;
}

// ---------------------------------------------------------------------------
// SELFTEST: unit checks + 4 planted tamper controls + fail-closed checks
// ---------------------------------------------------------------------------

int run_selftest(const std::string& verifier_bin, const std::string& work_dir) {
    bool rans_ok = true;
    {
        std::vector<int64_t> tv = {0, 0, 0, 0, 1, -1, 2, -2, 0, 0, 123456789LL, -9876543210LL, 0, 42};
        std::vector<uint8_t> te(tv.size(), 0u);
        te[11] = 1u;
        conszip::ByteWriter w;
        conszip::encode_residual_stream(tv, &te, w);
        conszip::ByteReader r(w.buf.data(), w.buf.size());
        std::vector<int64_t> dv;
        std::vector<uint8_t> de;
        if (!conszip::decode_residual_stream(r, tv.size(), dv, &de) ||
            r.rem() != 0 || dv != tv || de != te) {
            rans_ok = false;
        }
    }

    // Small 16^3 scalar test (nonneg=true with zero vacuum pocket)
    auto sf = gen_shock_density(16, 16, 16);
    double s_eps = scalar_range(sf) * 1e-3;
    auto se = conszip::encode_conszip_scalar(sf, 16, 16, 16, 4, s_eps, true);
    auto sd = conszip::decode_conszip_scalar(se.chunk);
    conszip::ScalarHeader qh;
    std::vector<int64_t> qboxes;
    bool query_ok = se.ok && sd.ok &&
                    conszip::query_conszip_scalar_box_sums(se.chunk, qh, qboxes) &&
                    qboxes == se.box_sums_ref;

    std::string pkt_s = work_dir + "/st_scalar.pkt";
    bool scalar_clean_ok = false;
    if (query_ok && write_scalar_packet(pkt_s, 16, 16, 16, 4, 1, se.delta, s_eps,
                                        se.chunk, sf, sd.q_rec, se.box_sums_ref, qboxes)) {
        scalar_clean_ok = (invoke_verifier(verifier_bin, pkt_s) == 0);
    }

    // Small 16^3 curl tests: exact dyadic AND realistic FP32-rounded MAC grid
    auto cf_exact = gen_vortex_mhd(16, 16, 16, true);
    double c_eps = staggered_range(cf_exact) * 1e-3;
    auto ce = conszip::encode_conszip_curl(cf_exact, c_eps);
    auto cd = conszip::decode_conszip_curl(ce.chunk);
    std::string pkt_c = work_dir + "/st_curl.pkt";
    bool curl_clean_ok = false;
    if (ce.ok && cd.ok && write_curl_packet(pkt_c, 16, 16, 16, ce.delta_a, c_eps,
                                            ce.chunk, cf_exact, cd.fx_int, cd.fy_int, cd.fz_int)) {
        curl_clean_ok = (invoke_verifier(verifier_bin, pkt_c) == 0);
    }

    auto cf_fp32 = gen_vortex_mhd(16, 16, 16, false);
    auto ce_fp32 = conszip::encode_conszip_curl(cf_fp32, staggered_range(cf_fp32) * 1e-3);
    auto cd_fp32 = conszip::decode_conszip_curl(ce_fp32.chunk);
    bool curl_fp32_ok = ce_fp32.ok && cd_fp32.ok;
    if (curl_fp32_ok) {
        auto cm = measure_curl(cf_fp32, cd_fp32.f_rec, &cd_fp32.fx_int, &cd_fp32.fy_int, &cd_fp32.fz_int);
        curl_fp32_ok = (cm.max_div_int == 0 && cm.max_linf <= staggered_range(cf_fp32) * 1e-3);
    }

    // Fail-closed non-solenoidal rejection test
    auto cf_bad = cf_exact;
    cf_bad.fx[0] += 0.5f;
    auto ce_bad = conszip::encode_conszip_curl(cf_bad, c_eps);
    bool non_solenoidal_rejected = !ce_bad.ok;

    // 4 Planted Tamper Controls (ALL MUST BE REJECTED!)
    // M1: perturb q_rec[0] by +1 (breaks box sum & global sum while within Linf)
    bool m1_rejected = false;
    if (scalar_clean_ok) {
        auto q_mut = sd.q_rec;
        // Find an interior cell where +1 stays within Linf
        size_t pick = 0;
        for (size_t i = 0; i < q_mut.size(); ++i) {
            if (std::fabs(se.delta * static_cast<double>(q_mut[i] + 1) - static_cast<double>(sf[i])) <= s_eps) {
                pick = i;
                break;
            }
        }
        q_mut[pick] += 1;
        std::string pm1 = work_dir + "/st_m1.pkt";
        write_scalar_packet(pm1, 16, 16, 16, 4, 1, se.delta, s_eps,
                            se.chunk, sf, q_mut, se.box_sums_ref, qboxes);
        m1_rejected = (invoke_verifier(verifier_bin, pm1) != 0);
        std::remove(pm1.c_str());
    }

    // M2: flip bit 0 of header global_sum_int (byte offset 37)
    bool m2_rejected = false;
    if (scalar_clean_ok && se.chunk.size() > 65) {
        auto ch_mut = se.chunk;
        ch_mut[37] ^= 0x01u;
        auto dec_mut = conszip::decode_conszip_scalar(ch_mut);
        std::string pm2 = work_dir + "/st_m2.pkt";
        write_scalar_packet(pm2, 16, 16, 16, 4, 1, se.delta, s_eps,
                            ch_mut, sf, sd.q_rec, se.box_sums_ref, qboxes);
        m2_rejected = (!dec_mut.ok) && (invoke_verifier(verifier_bin, pm2) != 0);
        std::remove(pm2.c_str());
    }

    // M3: inject div_h F != 0 by perturbing fx_int at center face by +1
    bool m3_rejected = false;
    if (curl_clean_ok) {
        auto ix_mut = cd.fx_int;
        ix_mut[conszip::idx3(8, 8, 8, 17, 16)] += 1;
        std::string pm3 = work_dir + "/st_m3.pkt";
        write_curl_packet(pm3, 16, 16, 16, ce.delta_a, c_eps,
                          ce.chunk, cf_exact, ix_mut, cd.fy_int, cd.fz_int);
        m3_rejected = (invoke_verifier(verifier_bin, pm3) != 0);
        std::remove(pm3.c_str());
    }

    // M4: corrupt 1 byte in rANS payload AND truncate by 5 bytes (bounds-safety + CRC)
    bool m4_rejected = false;
    if (scalar_clean_ok && se.chunk.size() > 80) {
        auto ch_flip = se.chunk;
        ch_flip[ch_flip.size() - 10] ^= 0x80u;
        auto dec_flip = conszip::decode_conszip_scalar(ch_flip);
        auto ch_trunc = se.chunk;
        ch_trunc.resize(ch_trunc.size() - 5);
        auto dec_trunc = conszip::decode_conszip_scalar(ch_trunc);
        std::string pm4 = work_dir + "/st_m4.pkt";
        write_scalar_packet(pm4, 16, 16, 16, 4, 1, se.delta, s_eps,
                            ch_flip, sf, sd.q_rec, se.box_sums_ref, qboxes);
        m4_rejected = (!dec_flip.ok) && (!dec_trunc.ok) && (invoke_verifier(verifier_bin, pm4) != 0);
        std::remove(pm4.c_str());
    }

    std::remove(pkt_s.c_str());
    std::remove(pkt_c.c_str());

    bool all_ok = rans_ok && query_ok && scalar_clean_ok && curl_clean_ok &&
                  curl_fp32_ok && non_solenoidal_rejected &&
                  m1_rejected && m2_rejected && m3_rejected && m4_rejected;

    std::cout << "{\"mode\":\"selftest\""
              << ",\"rans_ok\":" << (rans_ok ? "true" : "false")
              << ",\"query_ok\":" << (query_ok ? "true" : "false")
              << ",\"scalar_clean_ok\":" << (scalar_clean_ok ? "true" : "false")
              << ",\"curl_clean_ok\":" << (curl_clean_ok ? "true" : "false")
              << ",\"curl_fp32_ok\":" << (curl_fp32_ok ? "true" : "false")
              << ",\"non_solenoidal_rejected\":" << (non_solenoidal_rejected ? "true" : "false")
              << ",\"m1_broken_box_sum_rejected\":" << (m1_rejected ? "true" : "false")
              << ",\"m2_header_sum_rejected\":" << (m2_rejected ? "true" : "false")
              << ",\"m3_injected_div_rejected\":" << (m3_rejected ? "true" : "false")
              << ",\"m4_payload_tamper_rejected\":" << (m4_rejected ? "true" : "false")
              << ",\"tamper_rejected_count\":" << (int(m1_rejected) + int(m2_rejected) + int(m3_rejected) + int(m4_rejected))
              << ",\"pass\":" << (all_ok ? "true" : "false")
              << "}\n";
    return all_ok ? 0 : 1;
}

// ---------------------------------------------------------------------------
// SMOKE: 4 deterministic 64^3 physical fields x 3 tolerances (eps_rel)
// ---------------------------------------------------------------------------

int run_smoke(const std::string& verifier_bin, const std::string& work_dir) {
    constexpr uint32_t kN = 64;
    constexpr uint32_t kBox = 8;
    const double eps_rels[3] = {1e-2, 1e-3, 1e-4};

    auto f_atm = gen_atm_smooth(kN, kN, kN);
    auto f_shock = gen_shock_density(kN, kN, kN);
    auto f_mhd = gen_vortex_mhd(kN, kN, kN, true);
    auto f_noise = gen_white_noise(kN, kN, kN);

    conszip::Sha256 corpus_h;
    corpus_h.update_f32_vec(f_atm);
    corpus_h.update_f32_vec(f_shock);
    corpus_h.update_f32_vec(f_mhd.fx);
    corpus_h.update_f32_vec(f_mhd.fy);
    corpus_h.update_f32_vec(f_mhd.fz);
    corpus_h.update_f32_vec(f_noise);
    std::string corpus_sha = corpus_h.hex_digest();

    conszip::Sha256 xisa_h;
    xisa_h.update(reinterpret_cast<const uint8_t*>(corpus_sha.data()), corpus_sha.size());

    bool k1_all_exact = true;
    int k2_1e3_wins = 0;
    int k2_1e4_wins = 0;
    double min_qp_speedup_phys = 1e9;
    double min_cz_mb_s_phys = 1e9;

    std::cout << std::setprecision(6);

    auto run_scalar_field = [&](const std::string& name, const std::vector<float>& fld,
                                bool nonneg, bool is_physical) {
        const double rng = scalar_range(fld);
        const size_t raw_b = fld.size() * sizeof(float);
        const double raw_mb = static_cast<double>(raw_b) / (1024.0 * 1024.0);

        for (double erel : eps_rels) {
            double eps = rng * erel;

            auto t0 = Clock::now();
            auto enc = conszip::encode_conszip_scalar(fld, kN, kN, kN, kBox, eps, nonneg);
            auto t1 = Clock::now();
            auto dec = conszip::decode_conszip_scalar(enc.chunk);
            auto t2 = Clock::now();

            conszip::ScalarHeader qh;
            std::vector<int64_t> qboxes;
            size_t q_bytes = 0;
            bool q_ok = enc.ok && dec.ok &&
                        conszip::query_conszip_scalar_box_sums(enc.chunk, qh, qboxes, &q_bytes) &&
                        qboxes == enc.box_sums_ref;

            std::string pkt = work_dir + "/verify_scalar.pkt";
            int v_rc = -1;
            if (q_ok && write_scalar_packet(pkt, kN, kN, kN, kBox, nonneg ? 1 : 0, enc.delta, eps,
                                            enc.chunk, fld, dec.q_rec, enc.box_sums_ref, qboxes)) {
                v_rc = invoke_verifier(verifier_bin, pkt);
                std::remove(pkt.c_str());
            }

            // Baselines (matched rANS backend)
            auto lor = conszip::run_lorenzo_rans(fld, kN, kN, kN, eps);
            auto itp = conszip::run_interp_rans(fld, kN, kN, kN, eps);
            auto b2 = Clock::now();
            auto qp = conszip::run_lorenzo_qp_repair_scalar(fld, kN, kN, kN, kBox, eps, nonneg);
            auto b3 = Clock::now();

            ScalarMetrics m_cz{};
            if (dec.ok && dec.f_rec.size() == fld.size()) {
                m_cz = measure_scalar(fld, dec.f_rec, kN, kN, kN, kBox);
            } else {
                m_cz.max_linf = 1e30;
            }
            auto m_lor = measure_scalar(fld, lor.rec, kN, kN, kN, kBox);
            auto m_itp = measure_scalar(fld, itp.rec, kN, kN, kN, kBox);
            auto m_qp = measure_scalar(fld, qp.rec, kN, kN, kN, kBox);

            size_t cz_b = std::max<size_t>(1, enc.chunk.size());
            double cr_cz = static_cast<double>(raw_b) / static_cast<double>(cz_b);
            double cr_lor = static_cast<double>(raw_b) / static_cast<double>(lor.bytes.size());
            double cr_itp = static_cast<double>(raw_b) / static_cast<double>(itp.bytes.size());
            double cr_qp = static_cast<double>(raw_b) / static_cast<double>(qp.bytes.size());

            double ratio_vs_lor = cr_cz / cr_lor;
            double ratio_vs_itp = cr_cz / cr_itp;
            double cz_enc_ms = std::max(1e-3, elapsed_ms(t0, t1));
            double cz_dec_ms = std::max(1e-3, elapsed_ms(t1, t2));
            double qp_enc_ms = std::max(1e-3, elapsed_ms(b2, b3));
            double cz_mb_s = raw_mb / (cz_enc_ms * 1e-3);
            double qp_speedup = qp_enc_ms / cz_enc_ms;

            bool case_exact = (enc.ok && dec.ok && q_ok && v_rc == 0 &&
                               m_cz.max_linf <= eps && (!nonneg || m_cz.neg_count == 0));
            if (!case_exact) k1_all_exact = false;

            if (is_physical) {
                if (std::fabs(erel - 1e-3) < 1e-9 && ratio_vs_lor >= 0.75) ++k2_1e3_wins;
                if (std::fabs(erel - 1e-4) < 1e-9 && ratio_vs_lor >= 0.75) ++k2_1e4_wins;
                min_qp_speedup_phys = std::min(min_qp_speedup_phys, qp_speedup);
                min_cz_mb_s_phys = std::min(min_cz_mb_s_phys, cz_mb_s);
            }

            // Cross-ISA digest over exact compressed bitstream + decoded output
            xisa_h.update(enc.chunk.data(), enc.chunk.size());
            xisa_h.update_f32_vec(dec.f_rec);

            std::cout << "{\"mode\":\"smoke_case\""
                      << ",\"field\":\"" << name << "\""
                      << ",\"kind\":\"scalar\""
                      << ",\"physical\":" << (is_physical ? "true" : "false")
                      << ",\"nonneg\":" << (nonneg ? "true" : "false")
                      << ",\"eps_rel\":" << erel
                      << ",\"eps_abs\":" << eps
                      << ",\"raw_bytes\":" << raw_b
                      << ",\"cz_bytes\":" << enc.chunk.size()
                      << ",\"lor_bytes\":" << lor.bytes.size()
                      << ",\"interp_bytes\":" << itp.bytes.size()
                      << ",\"qp_bytes\":" << qp.bytes.size()
                      << ",\"cr_cz\":" << cr_cz
                      << ",\"cr_lor\":" << cr_lor
                      << ",\"cr_interp\":" << cr_itp
                      << ",\"cr_qp\":" << cr_qp
                      << ",\"cr_ratio_vs_lor\":" << ratio_vs_lor
                      << ",\"cr_ratio_vs_interp\":" << ratio_vs_itp
                      << ",\"cz_escapes\":" << enc.escape_count
                      << ",\"query_bytes\":" << q_bytes
                      << ",\"query_reduction\":" << (static_cast<double>(raw_b) / static_cast<double>(std::max<size_t>(1, q_bytes)))
                      << ",\"cz_int_box_drift\":0"
                      << ",\"cz_max_linf\":" << m_cz.max_linf
                      << ",\"cz_box_drift_f64\":" << m_cz.max_box_mass_drift_f64
                      << ",\"lor_box_drift_f64\":" << m_lor.max_box_mass_drift_f64
                      << ",\"lor_global_drift_f64\":" << m_lor.global_mass_drift_f64
                      << ",\"interp_box_drift_f64\":" << m_itp.max_box_mass_drift_f64
                      << ",\"qp_box_drift_f64\":" << m_qp.max_box_mass_drift_f64
                      << ",\"qp_iters\":" << qp.qp_iters
                      << ",\"cz_enc_ms\":" << cz_enc_ms
                      << ",\"cz_dec_ms\":" << cz_dec_ms
                      << ",\"qp_enc_ms\":" << qp_enc_ms
                      << ",\"cz_mb_s_info\":" << cz_mb_s
                      << ",\"qp_speedup_info\":" << qp_speedup
                      << ",\"verifier_rc\":" << v_rc
                      << ",\"exact_ok\":" << (case_exact ? "true" : "false")
                      << "}\n";
        }
    };

    run_scalar_field("atm_smooth", f_atm, false, true);
    run_scalar_field("shock_density", f_shock, true, true);
    run_scalar_field("white_noise", f_noise, false, false);

    // Vector divergence-free MHD vortex field (div_h F == 0)
    {
        const double rng = staggered_range(f_mhd);
        const size_t raw_b = f_mhd.raw_bytes();
        const double raw_mb = static_cast<double>(raw_b) / (1024.0 * 1024.0);

        for (double erel : eps_rels) {
            double eps = rng * erel;

            auto t0 = Clock::now();
            auto enc = conszip::encode_conszip_curl(f_mhd, eps);
            auto t1 = Clock::now();
            auto dec = conszip::decode_conszip_curl(enc.chunk);
            auto t2 = Clock::now();

            std::string pkt = work_dir + "/verify_curl.pkt";
            int v_rc = -1;
            if (enc.ok && dec.ok && write_curl_packet(pkt, kN, kN, kN, enc.delta_a, eps,
                                                      enc.chunk, f_mhd, dec.fx_int, dec.fy_int, dec.fz_int)) {
                v_rc = invoke_verifier(verifier_bin, pkt);
                std::remove(pkt.c_str());
            }

            // Baselines on all 3 staggered face arrays
            auto lx = conszip::run_lorenzo_rans(f_mhd.fx, kN + 1, kN, kN, eps);
            auto ly = conszip::run_lorenzo_rans(f_mhd.fy, kN, kN + 1, kN, eps);
            auto lz = conszip::run_lorenzo_rans(f_mhd.fz, kN, kN, kN + 1, eps);
            auto ix = conszip::run_interp_rans(f_mhd.fx, kN + 1, kN, kN, eps);
            auto iy = conszip::run_interp_rans(f_mhd.fy, kN, kN + 1, kN, eps);
            auto iz = conszip::run_interp_rans(f_mhd.fz, kN, kN, kN + 1, eps);
            auto b2 = Clock::now();
            auto qp = conszip::run_lorenzo_qp_repair_vector(f_mhd, eps);
            auto b3 = Clock::now();

            conszip::StaggeredField lor_f{kN, kN, kN, lx.rec, ly.rec, lz.rec};
            conszip::StaggeredField itp_f{kN, kN, kN, ix.rec, iy.rec, iz.rec};
            CurlMetrics m_cz{};
            if (dec.ok && dec.f_rec.fx.size() == f_mhd.fx.size()) {
                m_cz = measure_curl(f_mhd, dec.f_rec, &dec.fx_int, &dec.fy_int, &dec.fz_int);
            } else {
                m_cz.max_linf = 1e30;
                m_cz.max_div_int = 1;
            }
            auto m_lor = measure_curl(f_mhd, lor_f, nullptr, nullptr, nullptr);
            auto m_itp = measure_curl(f_mhd, itp_f, nullptr, nullptr, nullptr);
            auto m_qp = measure_curl(f_mhd, qp.rec, nullptr, nullptr, nullptr);

            size_t lor_b = lx.bytes.size() + ly.bytes.size() + lz.bytes.size();
            size_t itp_b = ix.bytes.size() + iy.bytes.size() + iz.bytes.size();
            size_t cz_b = std::max<size_t>(1, enc.chunk.size());

            double cr_cz = static_cast<double>(raw_b) / static_cast<double>(cz_b);
            double cr_lor = static_cast<double>(raw_b) / static_cast<double>(lor_b);
            double cr_itp = static_cast<double>(raw_b) / static_cast<double>(itp_b);
            double cr_qp = static_cast<double>(raw_b) / static_cast<double>(qp.total_bytes);

            double ratio_vs_lor = cr_cz / cr_lor;
            double ratio_vs_itp = cr_cz / cr_itp;
            double cz_enc_ms = std::max(1e-3, elapsed_ms(t0, t1));
            double cz_dec_ms = std::max(1e-3, elapsed_ms(t1, t2));
            double qp_enc_ms = std::max(1e-3, elapsed_ms(b2, b3));
            double cz_mb_s = raw_mb / (cz_enc_ms * 1e-3);
            double qp_speedup = qp_enc_ms / cz_enc_ms;

            bool case_exact = (enc.ok && dec.ok && v_rc == 0 &&
                               m_cz.max_div_int == 0 && m_cz.max_linf <= eps);
            if (!case_exact) k1_all_exact = false;

            if (std::fabs(erel - 1e-3) < 1e-9 && ratio_vs_lor >= 0.75) ++k2_1e3_wins;
            if (std::fabs(erel - 1e-4) < 1e-9 && ratio_vs_lor >= 0.75) ++k2_1e4_wins;
            min_qp_speedup_phys = std::min(min_qp_speedup_phys, qp_speedup);
            min_cz_mb_s_phys = std::min(min_cz_mb_s_phys, cz_mb_s);

            xisa_h.update(enc.chunk.data(), enc.chunk.size());
            xisa_h.update_f32_vec(dec.f_rec.fx);
            xisa_h.update_f32_vec(dec.f_rec.fy);
            xisa_h.update_f32_vec(dec.f_rec.fz);

            std::cout << "{\"mode\":\"smoke_case\""
                      << ",\"field\":\"vortex_mhd\""
                      << ",\"kind\":\"curl_vector\""
                      << ",\"physical\":true"
                      << ",\"eps_rel\":" << erel
                      << ",\"eps_abs\":" << eps
                      << ",\"raw_bytes\":" << raw_b
                      << ",\"cz_bytes\":" << enc.chunk.size()
                      << ",\"lor_bytes\":" << lor_b
                      << ",\"interp_bytes\":" << itp_b
                      << ",\"qp_bytes\":" << qp.total_bytes
                      << ",\"cr_cz\":" << cr_cz
                      << ",\"cr_lor\":" << cr_lor
                      << ",\"cr_interp\":" << cr_itp
                      << ",\"cr_qp\":" << cr_qp
                      << ",\"cr_ratio_vs_lor\":" << ratio_vs_lor
                      << ",\"cr_ratio_vs_interp\":" << ratio_vs_itp
                      << ",\"cz_max_div_int\":" << m_cz.max_div_int
                      << ",\"cz_max_div_f64\":" << m_cz.max_div_f64
                      << ",\"cz_max_linf\":" << m_cz.max_linf
                      << ",\"cz_gauge_residual\":" << enc.gauge_residual
                      << ",\"lor_max_div_f64\":" << m_lor.max_div_f64
                      << ",\"interp_max_div_f64\":" << m_itp.max_div_f64
                      << ",\"qp_max_div_f64\":" << m_qp.max_div_f64
                      << ",\"qp_sor_iters\":" << qp.sor_iters
                      << ",\"cz_enc_ms\":" << cz_enc_ms
                      << ",\"cz_dec_ms\":" << cz_dec_ms
                      << ",\"qp_enc_ms\":" << qp_enc_ms
                      << ",\"cz_mb_s_info\":" << cz_mb_s
                      << ",\"qp_speedup_info\":" << qp_speedup
                      << ",\"verifier_rc\":" << v_rc
                      << ",\"exact_ok\":" << (case_exact ? "true" : "false")
                      << "}\n";
        }
    }

    bool k2_bitrate_pass = (k2_1e3_wins >= 2 && k2_1e4_wins >= 2);
    bool smoke_pass = k1_all_exact && k2_bitrate_pass;
    std::string xisa_sha = xisa_h.hex_digest();

    std::cout << "{\"mode\":\"smoke_summary\""
              << ",\"cases_total\":12"
              << ",\"k1_all_exact\":" << (k1_all_exact ? "true" : "false")
              << ",\"k2_1e3_wins\":" << k2_1e3_wins
              << ",\"k2_1e4_wins\":" << k2_1e4_wins
              << ",\"k2_bitrate_pass\":" << (k2_bitrate_pass ? "true" : "false")
              << ",\"min_qp_speedup_phys_info\":" << min_qp_speedup_phys
              << ",\"min_cz_mb_s_phys_info\":" << min_cz_mb_s_phys
              << ",\"corpus_digest_sha256\":\"" << corpus_sha << "\""
              << ",\"cross_isa_digest\":\"" << xisa_sha << "\""
              << ",\"pass\":" << (smoke_pass ? "true" : "false")
              << "}\n";
    return smoke_pass ? 0 : 1;
}

} // namespace

int main(int argc, char** argv) {
    if (argc != 4) {
        std::cerr << "usage: cons_zip_smoke <selftest|smoke> <verifier_bin> <work_dir>\n";
        return 2;
    }
    std::string mode = argv[1];
    std::string verifier_bin = argv[2];
    std::string work_dir = argv[3];
    if (mode == "selftest") return run_selftest(verifier_bin, work_dir);
    if (mode == "smoke") return run_smoke(verifier_bin, work_dir);
    std::cerr << "unknown mode: " << mode << "\n";
    return 2;
}
