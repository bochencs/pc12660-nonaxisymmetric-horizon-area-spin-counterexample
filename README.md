# PC-12660: Counterexample to the Quasilocal Area–Spin Inequality Without Axial Symmetry

Complete negative resolution of **PC-12660** (*Quasilocal area–spin inequality without axial symmetry of the horizon*).

## Main Result (`PROOF.md`)

Under all quasilocal hypotheses of PC-12660 ($G=c=1$, $\Lambda=0$, smooth closed spherical horizon section $S$ with zero outward null expansion, spacetime outer stability, and **strict dominant energy condition** $G(u,v) > 0$ for all nonzero future causal pairs $(u,v)$ on an open 4D spacetime neighborhood of $S$), removing axial symmetry **refutes** $A \ge 8\pi J_K$ for Korzyński's divergence-free conformal angular momentum $J_K$ (`arXiv:0707.2824`):

1. **Explicit Nonaxisymmetric Metric & Strict DEC Spacetime:** Taking $q = H^{-1}\sigma$ on $S^2$ with $H = s + (1+s/4)x^2 + y^2$ ($0 < s = \varepsilon^2 \le 1$) and co-closed connection one-form $\omega = *_{\sigma} d(\varepsilon x / (8H))$ yields $K > 0$ and $|\omega|_q^2 / K \le 1/44$ everywhere, strictly nonaxisymmetric geometry (isolated nondegenerate anisotropic critical point of $K$ at the north pole excludes any $S^1$ isometry), and a smooth 4D spacetime metric $g = -dt^2 + h + 2tP + t^2B$ realizing $S$ as a stably outermost marginally trapped sphere with $G|_{t=0} = \rho\,dt\otimes dt$ ($\rho \ge 7s/81 > 0$) and strict DEC across a uniform open 4D collar neighborhood.
2. **Explicit Violation & Unbounded Ratio:** By antipodal parity the three conformal boosts vanish identically while the transverse rotation yields a large physical-area moment, giving an explicit member satisfying
   $$A \le 196\pi < 16384\pi \le 8\pi J_K,$$
   and as $\varepsilon \to 0^+$ the dimensionless ratio $8\pi J_K / A$ is **unbounded above** within this admissible class.

**Explicit scope note:** The counterexample uses $\Lambda = 0$ and a smooth stress tensor $T_{ab} = G_{ab}/(8\pi)$ obeying the strict dominant energy condition on an open 4D neighborhood of $S$; it does not claim global event-horizon embedding, asymptotic flatness, or realization by a fixed matter field.

## Contents

- `PROOF.md`: Complete, self-contained proof.
- `PC12660.lean`: Lean 4.35.0 / Mathlib v4.35.0 companion formalizing 16 core theorems (pointwise curvature/connection comparisons, zero-boost simplification, strip integral, and dyadic area bounds) with `-DwarningAsError=true`, zero `sorry`, and standard axioms `[propext, Classical.choice, Quot.sound]` only.
- `verify_pc12660.py`: Standard-library offline verifier checking polynomial identities, 49 intervals, 2,048 rational surface tests, 18 direct 4D Einstein tensor evaluations, and five negative controls.
- `outputs/verification_output.txt`: Recorded verification transcript.
- `trace/session_trace.jsonl` & `AI_TRAJECTORY.md`: Redacted chronological UTC session trajectory.
- `SHA256SUMS.txt`: File integrity manifest.

## Reproducibility

```sh
sh check_lean.sh
python3 -I -B verify_pc12660.py
shasum -a 256 -c SHA256SUMS.txt
```
