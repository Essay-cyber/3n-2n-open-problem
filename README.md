# Waring’s floor problem

[![Verification](https://github.com/Essay-cyber/3n-2n-open-problem/actions/workflows/verify.yml/badge.svg)](https://github.com/Essay-cyber/3n-2n-open-problem/actions/workflows/verify.yml)
[![Code License: MIT](https://img.shields.io/badge/Code-MIT-blue.svg)](LICENSE)
[![Docs License: CC BY 4.0](https://img.shields.io/badge/Manuscripts-CC%20BY%204.0-lightgrey.svg)](LICENSE)

**English** | **[简体中文](README_zh.md)** | **[Panoramic Overview (F1–F104)](overview/RESEARCH_OVERVIEW.md)**

**The conjecture remains open.** Does the following equality hold for every integer $n\ge 2$?

$$
\left\lfloor\frac{3^n-1}{2^n-1}\right\rfloor
=\left\lfloor(3/2)^n\right\rfloor
$$

For $x_n=(3/2)^n$, failure is equivalent to $0<\lceil x_n\rceil-x_n<(3/4)^n$. The challenge is to rule out even one such index. The drafts do not improve the unconditional effective distance base for all indices.

## Latest research · 31 December 2026

[Guide to 41 new drafts](overview/RESEARCH_20261229_31.md) · [Reproduction guide](verify/independent_20261231/README.md) · [Latest manuscript](papers/independent/Waring_Full_Quotient_20261231.md)

**How many divisibility tests can a nonzero integer pass?** The notes of 29–31 December move from counting windows to studying quotient coefficients. Under the assumptions of the latest draft, the third coefficient $d_2$ is nonzero even though it is divisible by both $A^3$ and $B^4$, where $A$ is a power of 2 and $B$ is a power of 3. Joint divisibility alone leaves room for a nonzero value.

Assume a failure at $n\ge 20\,000\,000$. Set $V_n=\lceil(3/2)^n\rceil$, $E_n=2^nV_n-3^n$ and $m=\log_2(3^n/E_n)$. With the scaling, degree and height conditions of (1)–(5) in the [latest draft](papers/independent/Waring_Full_Quotient_20261231.md), the least coefficient height of a nontrivial integer polynomial relation among the 23 quotient coefficients satisfies

$$
2^{m/24-24}<\mu_\infty\le 2^{m/24+1}.
$$

Height here is the maximum absolute coefficient. The divisibility example also assumes $3\nmid V_n$. The exponent $1/24$ measures relation height in these coordinates. The effective distance bound for all indices remains unchanged.

| Suggested reading | Main result | What remains open |
|---|---|---|
| [23 quotient coefficients](papers/independent/Waring_Full_Quotient_20261231.md) | Section 4 bounds the minimum height from both sides. Section 7 extracts a 3-adic congruence of degree at most three. | Can the real and 3-adic conditions on the same coefficients exclude the actual error? |
| [Mixed scaling](papers/independent/Waring_Mixed_Scaling_20261231.md) | The first-layer test covers every positive error in the counterexample range. | The two exponents generally differ after scaling. The new point need not be another failure of the original equality. |
| [A three-dimensional test](papers/independent/Waring_Quotient_Alternative_20261231.md) | Inside the stated windows, one obtains a small quadratic value or separation of 19 quotient coefficients. | Sparsity among synthetic candidates cannot rule out the unique actual error. |

### Reproduce the two latest drafts

Run from the repository root with Python 3.12. These two checks use only the standard library.

~~~sh
python verify/independent_20261231/run_checks.py --group core
~~~

The [full reproduction guide](verify/independent_20261231/README.md) covers 39 Python scripts, two JavaScript appendices and a separate C++/GMP example. The badge above tracks the earlier workflow. The drafts await independent mathematical review.

### Earlier work

- [22 drafts from 27–28 December](overview/RESEARCH_20261227_28.md) cover Jacobi sums, conditional SAC results and rational lifts. [Reproduction guide](verify/independent_20261228/README.md)
- [Independent notes through 26 December](overview/F105_F129_INDEX.md#independent-notes) include shifted primes, the 20-block bound and its finite-certificate dependency.
- [F105–F129 manuscripts and checks](overview/F105_F129_INDEX.md) include the F121 prime windows and the F129 two-row integral method.
- [F1–F104 overview](overview/RESEARCH_OVERVIEW.md) and the sections below cover the early work on arithmetic tensor geometry.

---

## Executive Summary of Results (F1–F104)

The full research archive (F1–F104) is organized into **five thematic tracks**:

| Track | Theorems | Main Rigorous Results | Core Boundary / Remaining Gap |
| :--- | :--- | :--- | :--- |
| **1. Foundations & Local Congruence Lattices** | F1–F53 | Exact $p$-adic evaluation index formula (F50) for hypergeometric triples $P=(1-w)^m Q + w^A E$; two-band prime-power characterization; single-variable effective distance analysis. | Single-variable kernel hits the classical $\approx 0.58077$ barrier. |
| **2. Arithmetic Tensor Lattices & High-Multiplicity Roots** | F54–F66, F75, F82 | Uniform construction of exponentially small integer quadratics on the entire target interval $[x_n, x_n + (3/4)^n]$ for $n \ge 1.2 \times 10^{10}$ ($s \ge 0.1964M$, norm $< e^{-0.000075M}$); $k=256$ tensor rank pushed to **169** independent small polynomials ($< e^{-29M}$) and **191** ($< e^{-0.011M}$); any counterexample forces a **76-fold** (single) and **37-fold** (129+ polynomials) common integer root; proof that full post-merge integral tensor lattices coincide locally with product lattices at all singly-occurring primes (F82); 2-isogenous Frey curves & real period criteria (F66). | Non-vanishing at a hypothetical integer root remains open; volume/multiplicity alone cannot rule out a counterexample. |
| **3. Two-Band Continued Fractions & Denominator Exclusion** | F67–F74, F76 | Bidirectional continued-fraction criterion on $\xi = ((3/2)^n - b)/P$ forcing $q \mid P$ and $q'/q > e^{0.00167M}$; unconditional exclusion of small denominators yielding $q > e^{0.43164M} > P^{0.501} > \sqrt{P}$ (improved to $e^{0.64572M}$ when $v_2(Y)/n \ge 0.1932$); surviving divisor fraction $\lvert\mathcal{D}\rvert/\tau(P) < 10^{-465000}$ (pure divisor count, not a probability). | Additional divisibility factor collapses to $1$ at the large-denominator wall $q = P$; layer-151 direction switch is forced at $q = P$. |
| **4. Parameter Differentiation, Mod-$p^2$ & Binary Carries** | F77–F81 | Proof that full integral lattices admit no uniform extra mod-$p^2$ linear constraints (F77); Möbius-substitution proof that power-preserving derivatives stay inside the old lattice (F78); exact local index drop $v_p(I^{(\ell)}) = (r-\ell)_+((r-\ell)_++1)/2$ under ordinary differentiation (F79); explicit 3rd independent small quadratics breaking the common-root obstruction at $n=39, 63$ (F80); NAF zero-run and reverse carry constraints (F81). | Ordinary differentiation still faces the integrality wall $\lvert H(Y)\rvert \ge 1$ at a hypothetical integer root $q = 1$. |
| **5. Bivariate Rational Kernels, Multi-Pole Positivity & Sums of Squares** | F83–F104 | Rigorous exclusion of Selberg $(u-v)^{2h}$ kernels on $[x, x+0.581^n]$ across 367 parameter rectangles (F83–F84); complete classification of single-pole $1/(C-uv)$ cancellation (F85); 6-pole, 5-pole, 4-pole ($135, 153, 189, 2601$), and rational 3-pole exact log-cancelling constructions with **strict positivity on all of $\mathbb{R}$** (resolving non-vanishing); extra cancellation threshold lowered monotonically from $9.991n \to 8.043n \to 6.739n \to 6.643n$ bits at optimal $\beta_* \approx 0.381776$; exact $3, 7, 11, 17$-adic denominator formulas on infinite families and simultaneous multi-prime attainments at $n > 1.2 \times 10^{10}$; resultant uniqueness and 24 finite exclusion certificates for adjacent-row sums of squares (F102–F104). | Strictly positive constructions eliminate vanishing, but height remains positive ($6.643n$ bits for 4-pole; $0.3108n$ bits unreduced for sums of squares at $(0.838, 0.338)$). |

---

## Reproducing the F1–F104 checks

### Requirements

- **Python 3.10+** (standard library only; no `pip install` needed)
- **Node.js 18+** (optional, required only for `verify/f77_f81/verify_f80_certs.js` and `verify/f82_f86/selberg84.cjs`)

### Run Verification Suite

```bash
# List all available verification stages
python run_all_checks.py --list

# Run fast offline verification across all stages (CI default)
python run_all_checks.py --fast

# Run the complete verification suite (includes heavier interval/exhaustive checks)
python run_all_checks.py --all

# Run a single stage (e.g. f72_f76, f93_f98, f99_f104)
python run_all_checks.py --stage f72_f76
```

> By default, `run_all_checks.py` runs read-only verification and **never overwrites** precomputed certificates (`products54.py` and `gram.py` are opt-in via `--regenerate`).

---

## F1–F104 verification matrix

| Directory | Primary Command(s) | Runtime Env | Certified Scope |
| :--- | :--- | :--- | :--- |
| `verify/f11_f53` | `python check_f11.py`, `check_atg_*.py` | Python 3.10+ | Early F11–F53 spectral, interval, and prime-index checks |
| `verify/f54_f57` | `python verify54.py`, `python bounds54.py` | Python 3.10+ | 9 irreducible small quadratic JSON certificates; uniform volume bounds |
| `verify/f58_f62` | `python bounds58.py`, `gap59.py`, `roots62.py`, `audit58.py` | Python 3.10+ | Tensor ranks up to $k=256$; $n=39,63$ gaps; 76/37-fold vanishing orders |
| `verify/f63_f66` | `python bounds63.py`, `audit63.py`, `span65.py` | Python 3.10+ | 154/170 rank bounds; 264,825-row span checks; 4,054 integral models |
| `verify/f67_f71` | `python -I -S -B offline.py` | Python 3.10+ | 256-layer area certificates; 4.14M prime-power decisions; CF & centered tests |
| `verify/f72_f76` | `python -I -S -B offline.py` | Python 3.10+ | 9 distance groups; $q > P^{0.501}$; divisor fraction $<10^{-465000}$; 191-rank bounds |
| `verify/f77_f81` | `node verify_f80_certs.js` | Node.js | Exact BigInt lifts & norms for 3rd small quadratics at $n=39, 63$ |
| `verify/f82_f86` | `python -I -S -B offline.py` & `node selberg84.cjs` | Python 3.10+ & Node.js | F82 full hull tests; 367-rectangle Selberg exclusion; 6-pole exact heights |
| `verify/f87_f92` | `python verify.py`, `rates.py`, `height.py`, `rays.py` | Python 3.10+ | 225-term Bernstein positivity; 5-pole heights; 7/11-adic infinite rays |
| `verify/f93_f98` | `python check4.py`, `four.py`, `audit.py`, `joint.py`, `budget.py` | Python 3.10+ | 4-pole positivity & heights; simultaneous 7/11/13 and 3/17 valuations at $n>1.2\times 10^{10}$ |
| `verify/f99_f104` | `python audit.py`, `lift.py`, `bounds.py`, `smooth.py`, `compare.py`, `cross.py` | Python 3.10+ | Optimal $\beta_*$; 3 infinite 17-adic rays; 24 sum-of-squares exclusion certificates |

---

## Original F1–F104 repository layout

```text
3n-2n-open-problem/
├── README.md                         # English entry point (this file)
├── README_zh.md                      # Chinese entry point
├── CITATION.cff                      # Citation metadata (GitHub auto-BibTeX)
├── LICENSE                           # Dual license: MIT (code) + CC BY 4.0 (manuscripts)
├── run_all_checks.py                 # Unified offline verification runner
├── organize_repo.py                  # Local archive-to-repo organizer utility
├── .github/workflows/verify.yml      # GitHub Actions CI verification
├── overview/
│   └── RESEARCH_OVERVIEW.md          # Complete F1–F104 panoramic synthesis
├── papers/
│   ├── README.md                     # Manuscript index & numbering guide
│   ├── F11_F53_foundations/          # Early drafts & foundation notes (F11–F53)
│   ├── F54_F57_quadratic_merge/      # ATG_F54_F57.md / .pdf
│   ├── F58_F62_tensor_multiplicity/  # ATG_F58_F62.md / .pdf
│   ├── F63_F66_rank_and_bsd/         # ATG_F63_F66.md / .pdf
│   ├── F67_F71_cf_criterion/         # ATG_F67_F71.md / .pdf
│   ├── F72_F76_cf_lower_bound/       # ATG_F72_F76.md / .pdf
│   ├── F77_F81_derivatives_naf/      # ATG_F77_F81.md
│   ├── F82_F86_selberg_six_pole/     # ATG_F82_F86.md / .pdf
│   ├── F87_F92_five_pole_heights/    # ATG_F87_F92.md / .pdf
│   ├── F93_F98_four_pole_joint_primes/ # ATG_F93_F98.md / .pdf
│   └── F99_F104_opt_beta_and_sos/    # ATG_F99_F104.md / .pdf
└── verify/                           # Self-contained per-stage scripts, certificates & logs
```

---

## Citation & License

- **Citation**: Click **"Cite this repository"** on GitHub or use [`CITATION.cff`](CITATION.cff).
- **License**: All verification code and scripts are released under the **MIT License**. All research manuscripts, PDFs, and documentation are released under **CC BY 4.0**. See [`LICENSE`](LICENSE).
