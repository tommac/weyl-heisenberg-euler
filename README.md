# Weyl–Heisenberg clock-and-shift holonomy, modular Shoelace forms, and a non-homological proof of Euler's polyhedron formula

**Tom Maciejewski** · Preprint, 2026 · [Read the paper (PDF)](paper.pdf) · [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24907598.svg)](https://doi.org/10.5281/zenodo.24907598)

## Abstract

We establish an exact non-abelian operator-trace identity valid for every finite combinatorial map (ribbon graph) $M = (D; \sigma, \alpha, \varphi = \sigma\alpha)$ with $V$ vertices, $E$ edges, $F$ faces, and $c$ connected components, and for every odd integer $N \ge 3$. Equipping each pair of dual $\mathbb{Z}_N$-circulations $(a, b)$ on $M$ with its global modular Shoelace pairing $A_{\mathrm{tot}}(a, b) := 2^{-1}\sum_{f \in F}\sum_{1 \le r < s \le |f|} (\tilde{a}_{f,r}\tilde{b}_{f,s} - \tilde{b}_{f,r}\tilde{a}_{f,s}) \in \mathbb{Z}_N$, we prove by elementary $N \times N$ Weyl clock-and-shift matrix contractions—using no chain-complex rank-nullity, no spanning trees, no edge deletion-contraction induction, no group character theory, and no metric angles or height functions—that the uniform character expectation over dual circulation pairs satisfies $\mathbb{E}_{(a, b)}[\omega_N^{\,A_{\mathrm{tot}}(a, b)}] = N^{(V - E + F) - 2c}, \qquad \omega_N := e^{2\pi i / N}$. Three consequences follow immediately. First, by the unit-circle triangle inequality, every connected combinatorial map ($c = 1$) obeys Ree's inequality $V - E + F \le 2$. Second, for every odd prime $p$, the genus defect $2 - (V - E + F) = 2g$ equals the symplectic rank of $A_{\mathrm{tot}}$ over $\mathbb{F}_p$ and is therefore an even nonnegative integer. Third, on any connected planar map or convex polyhedron, decomposing dual $\mathbb{Z}_3$-circulations into simple directed dual cycles and applying a half-sided midpoint telescoping identity across Jordan curves shows that $A_{\mathrm{tot}}(a, b) = 0$ in $\mathbb{Z}_3$ identically (even across shared edges and primal bridges), yielding $3^{(V - E + F) - 2} = 1$ and hence an elementary proof of Euler's polyhedron formula $V - E + F = 2$.

## What was done

- Exact non-abelian operator-trace identity (Theorem 1): for every finite combinatorial map M = (D; sigma, alpha) with V vertices, E edges, F faces, and c components and every odd N >= 3, uniform character expectation of the modular Shoelace pairing A_tot(a, b) over Z_N dual circulations equals N^((V - E + F) - 2c), proved via Weyl clock-and-shift matrix contractions without chain complexes, spanning trees, or edge deletion-contraction.
- Immediate corollaries: Ree's inequality V - E + F <= 2 from |omega_N^k| = 1, and parity 2 - (V - E + F) = 2g as the symplectic rank of A_tot over F_p for every odd prime p.
- Non-homological proof of Euler's polyhedron formula V - E + F = 2 on connected planar maps (Theorem 2): decomposes Z_3 dual circulations into simple directed dual cycles and proves A_tot(a, b) = 0 mod 3 identically via a half-sided midpoint telescoping identity across Jordan curves, including shared edges and primal bridges.

## Contents

| File | What it is |
|---|---|
| [`paper.pdf`](paper.pdf) | The paper (11 pages) |
| [`paper.tex`](paper.tex) | Its LaTeX source |
| [`anc/verify.py`](anc/verify.py) | Standalone Python 3 verification suite (standard library only; ~1 second) checking face Shoelace cyclic invariance, Weyl matrix completeness, character expectations across genus 0/1/2 and disconnected maps, and dual-cycle midpoint telescoping. |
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
  doi    = {10.5281/zenodo.24907598},
}
```

## Status

This is a preprint and has not been peer reviewed. If you find an error, please open an issue.

## License

The paper is licensed under [CC BY 4.0](LICENSE). The code in `anc/` is under the [MIT License](LICENSE-CODE).
