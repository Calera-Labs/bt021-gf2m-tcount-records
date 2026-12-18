# Ancilla-free T-count and minimum-T-depth reductions for GF(2^m) quantum multipliers

Casey Lee Race  
Calera Computing, Inc.  
support@caleralabs.com  
ORCID [0009-0006-5237-1112](https://orcid.org/0009-0006-5237-1112)

Zenodo v2.0 DOI: [10.5281/zenodo.25393577](https://doi.org/10.5281/zenodo.25393577)  
Concept DOI (always resolves to latest): [10.5281/zenodo.25340202](https://doi.org/10.5281/zenodo.25340202)  
License: CC BY 4.0

This repository holds the preprint, OpenQASM 2.0 circuit certificates, canonical benchmark references, and standalone Python verifier for Revision 2.0 of **BT-021**.

Four ancilla-free circuits strictly beat all four primary published baselines available through December 2026 — Vandaele (*Quantum* 9:1860, 2025), AlphaTensor-Quantum (*Nat. Mach. Intell.* 2025), Khoruzhii et al. (`arXiv:2602.15285`, 2026), and Fisher et al. (`arXiv:2603.29894`, Aug 2026) — and every circuit attains the exact information-theoretic physical T-depth floor ⌈T / n⌉:

| Benchmark | Qubits (`n`) | T-count | Physical T-depth | Best prior T-count | Delta | CNOTs | Status |
|---|---:|---:|---:|---:|---:|---:|---|
| `gf2_8_mult` | 24 | **121** | **6** | 123 | −2 | 2,220 | Record |
| `gf2_12_mult` | 36 | **201** | **6** | 243 | −42 | 4,646 | Record |
| `gf2_16_mult` | 48 | **315** | **7** | 383 | −68 | 9,299 | Record (canonical Amy `.qc`) |
| `gf2_32_mult` | 96 | **713** | **8** | 1,177 | −464 | 40,136 | Record |

Four companion circuits (`gf2_5_mult`, `gf2_6_mult`, `gf2_9_mult`, `gf2_10_mult`) are retained transparently in `certificates/` without record claims.

The circuits and verifier are self-contained. Checking the certificates does not require any proprietary software from Calera.

## Check the circuits

Python 3 and NumPy are enough.

```bash
python3 verifier/verify_bt021_standalone.py
```

The verifier runs six independent checks on all eight `.qasm` files in `certificates/`:

1. `SHA256SUMS` integrity across all certificate files
2. Strict OpenQASM 2.0 `{cx, t, tdg, s, sdg, z}` gate conformance (0 ancillas)
3. Exact physical T-depth via ASAP dependency scheduling on parsed gates
4. Exact linear identity restoration (Iₙ) of the net CNOT map
5. Exact ℤ₈ multilinear normal-form equivalence against GF(2ᵐ) = 𝔽₂[t]/(p(t)) multiplication (and directly against Matthew Amy's canonical `gf2^m_mult.qc` files when present in `benchmarks_amy/`)
6. Computational-basis phase simulation (exhaustive 2¹⁵ = 32,768 states for `gf2_5_mult`, plus 100,000 deterministic states for each `m ≥ 6` circuit; 732,768 total evaluations)

## What is in this repository

| Path | Role |
|---|---|
| `preprint/` | Paper LaTeX source, figures, bibliography, and `main.pdf` (7 pp) |
| `certificates/` | Eight verified OpenQASM 2.0 circuits and `SHA256SUMS` |
| `benchmarks_amy/` | Six canonical `gf2^m_mult.qc` reference circuits for direct equivalence checks |
| `verifier/verify_bt021_standalone.py` | Independent Python 3 + NumPy verifier (no shared code with synthesis) |

## Zenodo checksums (v2.0)

| File | SHA-256 |
|---|---|
| `bt021_preprint.pdf` (`preprint/main.pdf`) | `48b0f99633f70371bdfcc244415ddf78defd4411649b64ed9bb5af861bf738fc` |
| `bt021_arxiv_source.tar.gz` | `22955ee984d816e2d2461822c673b93c573da4de178edc8d35e914f14b0f9e6a` |
| `bt021_verification_certificates.tar.gz` | `8f0df1512386ef56a02cd7de1f9390c08df0dae62cc2e0121f5dafe447796318` |

## Attribution

The six `.qc` files in `benchmarks_amy/` are canonical finite-field multiplier benchmarks from Matthew Amy's public benchmark suite, included here solely so `verifier/verify_bt021_standalone.py` can check direct circuit-to-circuit equivalence.

## Contact

support@caleralabs.com
