# Optimization constant certificates

Proofs and checkers for bounds on mathematical constants, one folder each.

| Constant | Bound | Files |
|---|---|---|
| Erdős minimum overlap (1b) | C₁b ≤ 0.380854886984126670 | [proof](erdos-minimum-overlap/PROOF.md) |
| Cap set growth constant (4a) | C₄ > 2.229710563 | [proof](cap-set-constant/PROOF.md) |
| Behrend constant for three-term progression-free sets (4c) | C₄c < 2.505333822 | [proof](behrend-constant/PROOF.md) |
| Real Grothendieck constant (10a) | 1.77325029862512 < K_G^ℝ < 1.77966856 | [upper](real-grothendieck-constant/PROOF.md) · [lower](real-grothendieck-constant/PROOF_lower.md) |
| Beardwood–Halton–Hammersley constant (12a) | 0.66575 < β₂ < 0.83422 | [proof](bhh-tsp-constant/PROOF.md) |
| Moser's convex worm cover constant (13a) | C₁₃a < 0.257574723012772 | [proof](moser-worm-cover/PROOF.md) |
| Lebesgue universal covering constant (13b) | C₁₃b < 0.84408618768656634 | [proof](lebesgue-universal-cover/PROOF.md) |
| Diagonal Ramsey numbers (17a) | lim sup R(k,k)^(1/k) < 3.4271; R(k,k) − (√2/e)·k·2^(k/2) → ∞ | [paper](diagonal-ramsey/paper/diagonal_ramsey_bounds.pdf) · [Zenodo](https://doi.org/10.5281/zenodo.25196116) |
| Tight knot constant (22a) | C₂₂a < 8.568893 | [proof](tight-knot-constant/PROOF.md) |
| Stanley–Wilf limit of 1324 (30a) | 32/3 ≤ C₃₀ < 12.994 | [paper](stanley-wilf-1324/paper/stanley-wilf-1324-bounds.pdf) · [Zenodo](https://doi.org/10.5281/zenodo.25215272) |
| Binary Chvátal–Sankoff constant (31a) | γ₂ < 0.82196291938286845 | [proof](chvatal-sankoff-constant/PROOF.md) |
| Square-lattice self-avoiding walk connective constant (38a) | μ > 2.632845 | [proof](saw-connective-constant/PROOF.md) |
| Bloch's constant (57a) | B < 0.47185675 | [proof](bloch-constant/PROOF.md) |
| Landau's constant (57b) | L ≥ 2581/5000 = 0.5162 | [proof](landau-constant/PROOF.md) |
| Fourier Entropy-Influence constant (71a) | C₇₁ ≥ C_mon > 6.52185116767 | [proof](fourier-entropy-influence/PROOF.md) |
| Metric TSP subtour-LP gap (75a) | C₇₅ ≤ 3/2 − 4.90·10⁻¹⁸ | [proof](tsp-subtour-lp-gap/PROOF.md) |
| Conway thrackle constant (78a) | C₇₈ ≤ 28/23 | [proof](conway-thrackle/PROOF.md) |
| Brun's constant (81a) | 1.84180169665638 < B < 2.076423 | [lower](brun-constant/PROOF.md) · [upper](brun-constant/PROOF_upper.md) |
| Schur–Siegel–Smyth trace constant (86a) | C₈₆ ≥ 1.80222466706 | [certificate](c86-lower/README.md) |
| Martinet constant for totally real fields (87a) | C₈₇ ≤ 833.2436468120313 | [proof](c87-upper/README.md) |
| No-three-in-line problem (98a) | C₉₈ > 1.5680058536 | [proof](no-three-in-line/PROOF.md) |
| Balance constant of finite posets, 1/3–2/3 conjecture (104a) | C₁₀₄ > 6141/20000 | [paper](one-third-two-thirds-conjecture/paper/balance-constant-6141-20000.pdf) · [Zenodo](https://doi.org/10.5281/zenodo.25201744) · [Lean](one-third-two-thirds-conjecture/lean)¹ |
| Kissing numbers | K₁₁ ≤ 865, K₁₂ ≤ 1347, K₁₈ ≤ 16368, K₁₉ ≤ 24366, K₂₃ ≤ 122084, K₄₂ ≤ 106531936; K₃₄ ≥ 401628, K₃₅ ≥ 446844, K₁₂₈ ≥ 9038737368832 | [paper](kissing-numbers/paper/kissing-numbers.pdf) · [Zenodo](https://doi.org/10.5281/zenodo.25199927) |

¹ The Lean proof takes the Kahn–Saks inequality and six results of Bai and Chan as hypotheses (`OneThird.Inputs`).
