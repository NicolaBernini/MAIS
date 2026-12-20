# MAIS-O59 part (i) — Partial Progress and Interval-Certified Maximiser

This is **work on a MAIS problem** (`MAIS-O59`, posed in `MAIS-A5` as Problem 6.1), addressing **part (i) only**. It is complementary to issue `#27` (which addressed the exact-purity clause of part (ii) only).

**Provenance & disclosure:** Directed by Nicola Bernini with AI assistance:
- **Anthropic Claude Fable 5.2** and **OpenAI ChatGPT Astra 6.3** — analytic derivations, geometric/Fourier proofs, adversarial audit of the no-pure-separator lemma, continuation numerics, and verification scripts (`verify_o59_spec.py`, `c5_certificate.py`).
- **Google Gemini Helium** — task coordination, draft synthesis, and local re-verification of `c5_certificate.py` and the single-pure-readout counterexample.

The analytic proofs have not yet been verified by a human mathematician. Offered under the repository's CC BY 4.0 terms. No claim of literature priority.

---

## Contents and Status Labels

| File | Content | Status |
| --- | --- | --- |
| `O59_part_i_writeup.md` | Full write-up of the linearisation, invariance failure, no-pure-separator lemma, and continuation results | mixed: `proved` / `numerical` / `heuristic` |
| `c5_certificate.py` | Self-contained 400-bit `mpmath.iv` Krawczyk + second-order certificate for the new strict local maximiser `q_{S†}` | `interval-certified` (reproduced locally) |
| `c5_enclosures_local_20261220.txt` | Full outward-rounded output of `c5_certificate.py` on Python 3.14.3 / `mpmath 1.3.0` | verification record |
| `verify_o59_spec.py` | Independent checker (`mpmath` only; derivatives via 90-digit central differences of the bare loss) | `numerical` (`ALL PASS`, error ≤ `5e-29`) |
| `verify_o59_spec_output_20261220.txt` | Output of `verify_o59_spec.py` across all 10 reference stationary points | verification record |
| `o59_spec_points.json` | 10 stationary points (`S†`, `S*_a`, `S*_b`, `D*`), 17-digit coordinates, `μ`, 29 eigenvalues to 30 digits | `numerical` |
| `o59_kkt_points.json` | KKT points `q_{S†}` and the issue `#27` maximiser (40 digits, active sets, multipliers) | `numerical` |
| `o59_results_summary.json` | Continuation thresholds, `r = 1` census, gradient-flow clusters, sector spectra | `numerical` (`float64`) |
| `o59_core.py`, `o59_mp.py` | Shared `float64` and `mpmath` implementations of loss, gradient, Hessian, and `J_⊥` | support code |

---

## Conventions

- Group `G = C_5 = Z/5Z`, width `m = 2`, activation `σ(x) = x^2`, weight decay `λ = 0`.
- Parameters `θ = (u_1, v_1, w_1, u_2, v_2, w_2) ∈ R^{30}` in the orthonormal real Fourier basis `(e_0, c_1, s_1, c_2, s_2)`, with `e_0 = 1/√5`, `c_k(a) = √(2/5) cos(2πka/5)`, `s_k(a) = √(2/5) sin(2πka/5)` for `k = 1, 2`.
- Logits: `f_θ(a,b)(c) = Σ_{i=1}^2 (u_i(a) + v_i(b))^2 w_i(c)`; loss `L_0`: mean cross-entropy over the 25 input pairs.
- Margins: `m_{a,b,c}(θ) = f_θ(a,b)(a+b mod 5) - f_θ(a,b)(c)` for `c ≠ a+b` (100 cubic forms); `γ(θ) = min m_{a,b,c}(θ)`.

---

## Reproduce

```bash
python -m pip install mpmath==1.3.0

# 1. Interval-arithmetic certificate for q_{S†} (49-coordinate infinity box radius 1e-32)
python c5_certificate.py > c5_enclosures.txt
# Expected last line: CERTIFIED strict local maximiser (49-coordinate infinity box radius 1e-32).

# 2. 90-digit finite-difference check of the 10 stationary points and their spectra
python verify_o59_spec.py o59_spec_points.json
# Expected last line: ALL PASS
```

---

## Key Verified Numbers

- **New strict local maximiser `q_{S†}` (interval-certified, `mpmath.iv` 400-bit):**
  - `γ_* ∈ [0.00084034622950298751717001821064320028613661431034655046, 0.00084034622950298751717001821064320028613661431034655047]`
  - 18 active constraints (`rank G = 18`, `dim T = 12`), `min λ_k > 1.654589e-5`, inactive margin gap `≥ 0.001488326`
  - `λ_max(H|_T) = -3γ_* ≤ -0.00252103868850896255`
  - Centred `[ρ_1]` energy fraction (each neuron): `0.966922729943651797367365...` (`δ ≈ 0.0331`), purer than issue `#27` (`0.9020547103...`)
- **Single-pure-readout counterexample** (`w_1(c) = cos(2πc/5 + π/10) ∈ [ρ_1]`, `w_2(c) = w_1(c) + 2 log(1 - w_1(c))`, `u_1 = v_1 = cos(2πa/5 + π/20)`, `u_2 = v_2 = sin(2πa/5 + π/20)`): all 100 margins strictly positive, `γ ≈ 0.0138036513575603` (verified at 50 digits).

## Not Claimed

Global maximality of `q_{S†}`; full enumeration of negative-margin KKT points, degenerate zero-field points, and Case S zero-margin strata; classification of pure stationary points with `μ ≠ 0` at arbitrary prescribed radii `r > 1`; anything about parts (ii) and (iii) beyond the reported numerical flow observations.
