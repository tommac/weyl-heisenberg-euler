# Weyl–Heisenberg clock-and-shift holonomy, modular Shoelace forms, and a non-homological proof of Euler's polyhedron formula

**Tom Maciejewski** · Preprint, 2026 · [Read the paper (PDF)](paper.pdf) · [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25215263.svg)](https://doi.org/10.5281/zenodo.25215263)

## Abstract

We establish a non-abelian matrix-trace identity valid for every finite combinatorial map (ribbon graph) $M = (D; \sigma, \alpha, \varphi = \sigma\alpha)$ with $V$ vertices, $E$ edges, $F$ faces, and $c$ connected components, and for every odd integer $N \ge 3$. Equipping each pair of dual $\mathbb{Z}_N$-circulations $(a, b)$ on $M$ with its global modular Shoelace pairing $A_{\mathrm{tot}}(a, b) := 2^{-1}\sum_{f \in F}\sum_{1 \le r < s \le |f|} (\tilde{a}_{f,r}\tilde{b}_{f,s} - \tilde{b}_{f,r}\tilde{a}_{f,s}) \in \mathbb{Z}_N$, we evaluate one unconstrained $N \times N$ Weyl clock-and-shift face-trace state sum in two ways—using cyclic $\mathbb{Z}_N$ Fourier orthogonality, without chain-complex rank-nullity, spanning-tree contraction, edge deletion-contraction induction, non-abelian representation theory, or metric angles—to prove that the uniform expectation over dual circulation pairs satisfies $\mathbb{E}_{(a, b)}[\omega_N^{\,A_{\mathrm{tot}}(a, b)}] = N^{(V - E + F) - 2c}, \qquad \omega_N := e^{2\pi i / N}$. Three consequences follow. First, by the unit-circle triangle inequality, every connected combinatorial map ($c = 1$) obeys the map specialization $V - E + F \le 2$ of the Jacques–Ree permutation inequality. Second, for every odd prime $p$, averaging first over $b$ identifies the combinatorial Euler defect $2 - (V - E + F)$ with the even symplectic rank $\operatorname{rank}_{\mathbb{F}_p}(A_{\mathrm{tot}}) = 2g \in 2\mathbb{Z}_{\ge 0}$. Third, on any connected map cellularly embedded on $S^2$ (in particular, any convex polyhedron), peeling dual $\mathbb{Z}_3$-circulations into simple directed dual cycles and applying Jordan separation via a disjoint midpoint-first region label $s : E \to \mathbb{Z}_3$ proves $A_{\mathrm{tot}}(a, b) = 0$ in $\mathbb{Z}_3$ identically, yielding $3^{(V - E + F) - 2} = 1$ and hence Euler's polyhedron formula $V - E + F = 2$.

## What was done

- Exact Weyl-Heisenberg trace expectation and combinatorial Euler-defect parity (Theorem 1(1)-(3)): for every finite combinatorial map M = (D; sigma, alpha) with V vertices, E edges, F faces, and c connected components, and every odd integer N >= 3, proves via two evaluations of the same N x N Weyl clock-and-shift face-trace state sum (using cyclic Z_N Fourier orthogonality, without spanning-tree reduction or chain-complex rank-nullity) that the uniform expectation of omega_N^(A_tot(a, b)) over dual Z_N-circulation pairs equals N^((V - E + F) - 2c), implying the map specialization V - E + F <= 2 of the Jacques-Ree inequality and proving for every odd prime p that 2 - (V - E + F) = rank_{F_p}(A_tot) = 2g.
- Disjoint Jordan midpoint cancellation and Euler's polyhedron formula (Theorem 1(4)): on any connected planar map embedded on S^2, peels dual Z_3-circulations into simple directed dual cycles and defines a disjoint global region-label function s : E -> Z_3 (assigning -2^(-1) first to cycle edges and testing open dual-edge interiors on noncycle edges) so every face contribution equals sum_{C_f} s(e(d)) b_tilde_d and telescopes across edges to A_tot == 0, giving 3^((V - E + F) - 2) = 1 and V - E + F = 2.
- Matrix-unit comparison and structural controls (Sections 1 & 5): compares Weyl edge completeness directly against standard matrix-unit ribbon-graph state sums (which supply N^V free vertex indices without filtering onto dual circulations or Shoelace phases), separates historical finite-group character, covering-enumeration, and 2D gauge-theory comparisons, and illustrates diagonal-operator, disconnected (c = 2), and torus (g = 1) controls alongside an explicit K_4 shared-edge sign calculation.

## Contents

| File | What it is |
|---|---|
| [`paper.pdf`](paper.pdf) | The paper (10 pages) |
| [`paper.tex`](paper.tex) | Its LaTeX source |
| [`anc/verify.py`](anc/verify.py) | Standalone Python 3 verification suite (standard library only; RuntimeError guards) checking symbolic Q-ring Shoelace cyclic invariance (3 <= k <= 7) and torus determinant, finite U(N) Weyl clock-and-shift relations (N in {3, 5, 9}, tol 10^-10..10^-12), exhaustive circulation-pair character averages on 16 map-modulus runs across g in {0, 1, 2} and c in {1, 2}, and consistency of the disjoint region-label formula across 23,691 face evaluations (3,565 sampled cycle pairs, cap 40 cycles/map) on four planar maps plus the explicit K_4 check. |
| [`anc/verification-output.txt`](anc/verification-output.txt) | What the scripts printed when this version was built |

## Checking the computations

```bash
python3 anc/verify.py
```

## Citing this paper

```bibtex
@misc{maciejewski2026weyleuler,
  author = {Maciejewski, Tom},
  title  = {Weyl–Heisenberg clock-and-shift holonomy, modular {Shoelace} forms, and a non-homological proof of {Euler}'s polyhedron formula},
  year   = {2026},
  note   = {Preprint},
  doi    = {10.5281/zenodo.25215263},
}
```

## Status

This is a preprint and has not been peer reviewed. If you find an error, please open an issue.

## License

The paper is licensed under [CC BY 4.0](LICENSE). The code in `anc/` is under the [MIT License](LICENSE-CODE).
