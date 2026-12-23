# How many bits does it take to match a quantum experiment?

**Paper title:** How many classical bits does a 12-qubit cross-entropy score require?

4 December 2026 · Benchmark analysis

In the 12-qubit experiment of Kretschmer and colleagues, Alice receives a random target state. Bob receives a random Clifford measurement and chooses one output string. He earns a high score by choosing strings that the target state makes likely in that measurement. How many bits would Alice have to send Bob for a classical protocol to match the score on average? [Original experiment and benchmark](https://arxiv.org/html/2509.07255v2#A7)

**A classical protocol reaching a population mean of 0.362 needs at least 107 bits in a fixed-width message. At 0.427 it needs at least 133 bits.** The inputs are independent, the target states are Haar-random, and the measurements are uniformly random Clifford measurements. Alice and Bob may share randomness and have unrestricted computing power. [Three-page proof (PDF)](proof.pdf) · [LaTeX source](proof.tex) · [Exact numerical certificate](checks/spectral_certificate.py)

| Target mean score | Published lower bound | Contributed draft’s spectral bound | With the scalar shift |
| --- | ---: | ---: | ---: |
| 0.362 | 62 bits | 86 bits | **107 bits** |
| 0.427 | 78 bits | 109 bits | **133 bits** |

These are lower bounds on fixed-width classical messages. The experiment reported a sample mean of 0.427 across 10,000 trials, with standard error 0.013. The authors used 0.362 as a conservative threshold five reported standard errors below the sample mean. The three columns evaluate the same two population thresholds. [Experimental results and original bounds](https://arxiv.org/html/2509.07255v2#A7)

## What buys the extra bits?

For each message from Alice, Bob has a rule for choosing an output. A matrix summarizes how well that rule scores on different target states. The contributed draft uses the fourth moment of random stabilizer states to bound how much weight the rule can put on any chosen subspace. This gives a lower bound on the information Alice’s message must carry. It also lets the bounds add across independent blocks, even when Alice encodes them all in a single message. [Spectral argument, p. 3](proof.pdf#page=3) · [Clifford fourth-moment decomposition](https://arxiv.org/abs/1609.08172)

The additional step in this note is to subtract a scalar multiple of the identity from each strategy matrix before bounding its exponential moment. We keep track of the scalar exactly, so the benchmark score stays the same. Choosing the scalar from the target score makes the final calculation a product of rational numbers. At 0.362 this product exceeds $2^{106}$, ruling out every 106-bit classical message. At 0.427 it exceeds $2^{132}$. For a batch, the real information bounds add before rounding to a whole number of bits. [Shift and independent-block proof, p. 2](proof.pdf#page=2)

## Reproduce the checks

Run these commands from this directory. The Python checker uses Python 3.9+ and the standard library. It builds the bounds on all 4096 spectral prefix sums, checks the concave majorant, and verifies both integer conclusions a second way by exact rational product comparisons.

```sh
python3 checks/spectral_certificate.py
(cd lean && lake exe cache get && lake env lean -DwarningAsError=true EntropyBound.lean)
```

Lean verifies the relative-entropy inequality for posterior densities on a probability space and its averaging over finitely many messages. The spectral estimates, the scalar shift and the independent-block argument are proved in the PDF. The project pins Lean 4.35.0 and its mathlib revision. [Lean theorems](lean/EntropyBound.lean) · [Pinned dependencies](lean/lake-manifest.json)

The spectral and additive certificates come from the contributed December 2026 draft *Extensive Quantum Information Supremacy on Noisy Quantum Computers*, which credits its authors and Claude for their development. The scalar shift, revised proof and verification files were developed in an AI-assisted review of that draft.

## Cite this paper

Markus Baumann. *How many classical bits does a 12-qubit cross-entropy score require?* Research Marginalia, version 1.0, 4 December 2026. [Release clifford-cross-entropy-v1.0](https://github.com/eybmits/research-marginalia/releases/tag/clifford-cross-entropy-v1.0)

```bibtex
@misc{baumann2026cliffordcrossentropy,
  author       = {Baumann, Markus},
  title        = {{How many classical bits does a 12-qubit cross-entropy score require?}},
  year         = {2026},
  month        = dec,
  howpublished = {Research Marginalia, GitHub},
  url          = {https://github.com/eybmits/research-marginalia/releases/tag/clifford-cross-entropy-v1.0},
  note         = {Version 1.0, 4 December 2026. Not peer reviewed}
}
```

The release keeps this version and its PDF fixed. The entry is also in [CITATION.bib](CITATION.bib).

[← Paper catalog](../../)
