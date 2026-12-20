# `cons-zip`: Single-Pass Exact-Integer Conservation-Preserving and Divergence-Free Scientific Field Compression

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25445591.svg)](https://doi.org/10.5281/zenodo.25445591)
[![License: Apache-2.0](https://img.shields.io/badge/License-Apache--2.0-blue.svg)](LICENSE)

**Author:** Keven Crick (`kevencrick@icloud.com`, ORCID: [0009-0005-1705-5205](https://orcid.org/0009-0005-1705-5205))  
**Version:** `1.0.0` (December 20, 2026) · **Zenodo DOI:** [`10.5281/zenodo.25445591`](https://doi.org/10.5281/zenodo.25445591) (Concept DOI: [`10.5281/zenodo.25445590`](https://doi.org/10.5281/zenodo.25445590))  
**Paper:** [`paper/main.pdf`](paper/main.pdf)  
**Scope & Honest Trade-off:** Standalone ISO C++20 single-pass exact-integer conservation-preserving lossy compressor (`src/cons_zip.hpp`), falsifier (`src/cons_zip_smoke.cpp`), and hash-disjoint clean-room verifier (`src/cons_zip_verify.cpp`). Verified byte-identically on `x86_64` and `aarch64` across $64^3$ synthetic fields with strict $L_\infty$ bounds, zero integer box/global mass drift, positivity, and exact staggered-grid $\mathrm{div}_h F = 0$. On a shared rANS backend, achieves higher compression ratios than conservation-preserving QP-repair on `9 / 9` physical-field cases, **but loses to unconstrained SZ3-style interpolation on every tested case (`0.13x–0.80x` of its ratio on physical fields)**. **Synthetic $64^3$ fields only; SDRBench / real-archive evaluation is not done; no real-archive storage claim is made. Priority is unassessed.**

---

## Prior Art

Related scientific compression and constraint-preservation work: SZ3 (`doi:10.1109/TBDATA.2022.3201176`), ZFP (`doi:10.1109/TVCG.2014.2346458`), MGARD-$\lambda$ (`doi:10.3390/app12136718`), Lifting MGARD (`doi:10.3934/ammc.2024021`), and Compression Safeguards (`doi:10.5194/gmd-19-11265-2026`).

## Reproducing Locally

```bash
sha256sum --strict -c SHA256SUMS
python3 repro/verify_all.py
```
