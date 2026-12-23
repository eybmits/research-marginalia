# The classical memory cost of barely beating a guess

**Paper title:** Classical memory at small bias for quadratic directional derivatives

4 December 2026 · Theory note

Alice knows a random quadratic polynomial over binary variables. She sends Bob one message. Bob then receives a direction, chooses any two points separated by that direction, and predicts whether their polynomial values differ. An ideal 98-qubit message lets him answer every time. **Even to answer correctly five times in eight on average, a classical protocol needs at least 844 bits.** This is a theorem for the input distribution below. The example uses an exact success threshold and requires no simulated noise parameters. [Three-page proof (PDF)](proof.pdf) · [LaTeX source](proof.tex) · [Exact calculation](checks/check_ddp.py)

## What the proof adds

The directional derivative task, its exact Clifford protocol, and a quadratic lower bound at constant success were already known. Anselm, Ding, Gilboa and Grewal explicitly identify concrete bounds at experimentally accessible sizes as a goal. Gavinsky's later moment estimate, specialized to this task, also implies a quadratic lower bound when the advantage over guessing is exponentially small. [Anselm et al., §1.2 and §6](https://arxiv.org/html/2610.05585v1) · [Gavinsky, Proposition 3.1](https://arxiv.org/html/2611.07318v1#S3)

The improvement is an explicit bound for each pattern of linear relations among Bob's chosen endpoints. It yields the 844-bit example and extends the guaranteed quadratic lower bound from every fixed exponent $0<c<1/10$ in the direct application of Gavinsky's estimate to every fixed $0<c<1/2$. Here the success probability is at least $1/2+2^{-cn}$. The theorem concerns the length of Alice's one-way message, with unrestricted local computation and shared randomness.

## From a success probability to a bit bound

Draw the coefficients of the linear and square-free quadratic terms of $q$ uniformly and independently. Draw Bob's direction $a$ uniformly from the binary vectors with first coordinate one, independently of $q$. Bob returns a point $x$ and a prediction of $q(x)+q(x+a)$ modulo two. For success probability at least $1/2+\delta$, every integer $k\ge 1$ gives

$$
m \ge k(n-1)+2k\log_2(2\delta)-\log_2 T_k,\qquad
T_k=\sum_{d=1}^{2k}\prod_{j=1}^{d-1}\frac{2^{4k-2j}-1}{2^j-1}.
$$

Here $T_k$ counts self-orthogonal binary codes of length $4k$ containing the all-ones vector. A tuple of Bob's answers contributes to the moment calculation if its derivative functionals sum to zero. The columns of its endpoint matrix then span one of those codes. For each fixed code, at most $|D|^k$ ordered tuples contribute, where $D$ is the set of possible directions. Controlling each type is what makes the finite bound possible. [Proof, pp. 2–3](proof.pdf#page=2) · [Christ's finite-group inequality](https://arxiv.org/abs/1307.8442)

## Verify the example and the algebra

Run the following from this directory with Python 3.10+ and Lean 4.35.0. Both checks use only their standard libraries.

```sh
python3 checks/check_ddp.py
(cd lean && lean -DwarningAsError=true Incidence.lean)
```

The Python checker computes $T_{18}$ exactly, verifies $2^{830}<T_{18}<2^{831}$, and recovers the 844-bit bound. It also enumerates the relevant codes of lengths 4, 6 and 8 and exhausts all choices of endpoints for $n=2,3$ at the tested moment orders. Lean verifies the derivative coefficient identity and the equivalence between a zero sum of those coefficients and a zero endpoint Gram matrix, for arbitrary lists of edges. The counting argument and communication bound are proved in the PDF. [Python checker](checks/check_ddp.py) · [Lean theorems](lean/Incidence.lean)

This note presents the energy lemma and its finite communication consequence from the contributed December 2026 draft *Quadratic, noise-robust and efficiently verifiable quantum memory advantage*. The draft acknowledges AI assistance with the analysis and computer checks. The present write-up and verification files were also prepared with AI assistance.

## Cite this paper

Markus Baumann. *Classical memory at small bias for quadratic directional derivatives*. Research Marginalia, version 1.0, 4 December 2026. [Release quadratic-memory-v1.0](https://github.com/eybmits/research-marginalia/releases/tag/quadratic-memory-v1.0)

```bibtex
@misc{baumann2026quadraticmemory,
  author       = {Baumann, Markus},
  title        = {{Classical memory at small bias for quadratic directional derivatives}},
  year         = {2026},
  month        = dec,
  howpublished = {Research Marginalia, GitHub},
  url          = {https://github.com/eybmits/research-marginalia/releases/tag/quadratic-memory-v1.0},
  note         = {Version 1.0, 4 December 2026. Not peer reviewed}
}
```

The release keeps this version and its PDF fixed. The entry is also in [CITATION.bib](CITATION.bib).

[← Paper catalog](../../)
