# How much memory does it take to predict a quantum stream?

**Paper title** — Classical memory for quantum streams with independent inputs

26 December 2026 · Theory note

A machine reads a stream of independent inputs, one at a time. At each step it tries to predict the expectation value of a quantum measurement. How much does it need to remember if it cannot go back and reread the stream?

[Paper (PDF)](paper.pdf) · [LaTeX source](paper.tex) · [Lean](lean/) · [Citation](#cite-this-paper)

## The result

For a device with $n$ qubits, horizon $H$ and normalized error $\varepsilon=\delta/w$, a classical machine can use $O(n\varepsilon^{-2}\log(2H))$ retained bits when each update mixes a unital channel with a reset of the whole register. A unital channel leaves the maximally mixed state unchanged. The reset probability and the state used for a reset may depend on the input. The guarantee controls mean squared error at each time, averaged over inputs and any simulator randomness.

The lower bound uses independently rotated phases and a later query that chooses which information matters. It matches the upper bound up to constants when $0<\varepsilon\le1/4$ and $n\ge2\lfloor\log_2(1/(8\varepsilon^2))\rfloor$, even when the error is averaged over time.

The model allows a free clock, shared randomness and arbitrary computation between inputs. It counts only retained bits. The theorem concerns a scalar expectation. It gives no guarantee of efficient running time or of sampling a joint output history.

## Which part remains open

The [earlier conjecture](../noisy-quantum-memory/) asks about arbitrary channels under a forgetting assumption. The proof gives logarithmic dependence on the memory time in the unital and full-reset class. For unrestricted channels the general estimate here is still linear in the effective window length.

## Verification

The argument in the paper is analytic. [Stream.lean](lean/Stream.lean) checks the scalar measurement inequality, finite weighted centroid and orthogonality identities, the compression budget, entropy accounting and accumulation of phase loss under their stated hypotheses. The quantum measurement and entropy arguments, construction of the partitions, extension to general input laws and full simulation theorem are in the written proof.

Use Lean 4.35.0 and Lake. The first run downloads [Mathlib at this revision](https://github.com/leanprover-community/mathlib4/tree/56a005855ea17e0b0958f73ec801ae140b0a1679) and its cache.

```sh
(cd lean && lake update && lake exe cache get && lake build)
```

To rebuild the paper, run `pdflatex -interaction=nonstopmode -halt-on-error paper.tex` twice, then once more if the references have changed.

## Provenance

This note extends [How much classical memory is a noisy quantum memory worth?](../noisy-quantum-memory/). The proof, checks and manuscript were developed with OpenAI Codex in a research session directed by Markus Baumann. The note has not been peer reviewed.

## Cite this paper

Markus Baumann. *Classical memory for quantum streams with independent inputs*. Research Marginalia, [version 1.0](https://github.com/eybmits/research-marginalia/releases/tag/independent-stream-memory-v1.0), 26 December 2026.

```bibtex
@misc{baumann2026independentstreammemory,
  author       = {Baumann, Markus},
  title        = {{Classical memory for quantum streams with independent inputs}},
  year         = {2026},
  month        = dec,
  howpublished = {Research Marginalia, GitHub},
  url          = {https://github.com/eybmits/research-marginalia/releases/tag/independent-stream-memory-v1.0},
  note         = {Version 1.0, 26 December 2026. Not peer reviewed}
}
```

[← Paper catalog](../../)
