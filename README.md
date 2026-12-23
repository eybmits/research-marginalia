# <img src="assets/exploratory-research.png" alt="Exploratory Research" width="100%">

I collect short papers on questions that arise during larger research projects. Each paper explains what I tried, what the evidence shows and where the result applies.

## Paper catalog

| Paper | The big picture | Files |
| :--- | :--- | :---: |
| [**A small extra gate can make quantum memory hard to replace**](papers/quantum-dynamics-and-learning/one-t-gate-memory/)<br><sub>Theory paper · 23 Dec 2026 · [What else was tried](papers/quantum-dynamics-and-learning/one-t-gate-memory/RESEARCH_LOG.md)</sub> | Some quantum circuits that take in a series of inputs can be replaced by very little classical memory. In theory, adding the right gate to every step almost always makes replacing them exponentially costly, but only for extremely long inputs. | [**PDF**](papers/quantum-dynamics-and-learning/one-t-gate-memory/paper.pdf)<br>[LaTeX](papers/quantum-dynamics-and-learning/one-t-gate-memory/paper.tex)<br>[Cite](papers/quantum-dynamics-and-learning/one-t-gate-memory/#cite-this-paper) |
| [**What is a noisy quantum memory worth in ordinary bits?**](papers/quantum-dynamics-and-learning/noisy-quantum-memory/)<br><sub>Theory paper · 23 Dec 2026 · [What else was tried](papers/quantum-dynamics-and-learning/noisy-quantum-memory/RESEARCH_LOG.md)</sub> | Even a noisy quantum memory can take exponentially more classical memory to match. Specially built tasks can reveal this, while common benchmarks with random inputs usually cannot. | [**PDF**](papers/quantum-dynamics-and-learning/noisy-quantum-memory/paper.pdf)<br>[LaTeX](papers/quantum-dynamics-and-learning/noisy-quantum-memory/paper.tex)<br>[Cite](papers/quantum-dynamics-and-learning/noisy-quantum-memory/#cite-this-paper) |
| [**Undo a quantum computation to reveal its noise**](papers/quantum-dynamics-and-learning/iqp-echo-learning/)<br><sub>Theory paper · 23 Dec 2026</sub> | When noise makes a quantum computer’s output look almost random, the error rate is hard to read off. For one family of circuits, making the gates cancel exposes it with far fewer measurements. | [**PDF**](papers/quantum-dynamics-and-learning/iqp-echo-learning/paper.pdf)<br>[LaTeX](papers/quantum-dynamics-and-learning/iqp-echo-learning/paper.tex)<br>[Cite](papers/quantum-dynamics-and-learning/iqp-echo-learning/#cite-this-paper) |
| [**Making errors in a quantum memory cancel each other out**](papers/quantum-information-and-algorithms/surface-code-signs/)<br><sub>Theory paper · 23 Dec 2026</sub> | Flipping selected qubits before and after a storage period makes many small, systematic errors cancel. In an idealised error-correcting memory, the gain over even the best correction afterwards grows exponentially with the width of the qubit grid. | [**PDF**](papers/quantum-information-and-algorithms/surface-code-signs/paper.pdf)<br>[LaTeX](papers/quantum-information-and-algorithms/surface-code-signs/paper.tex)<br>[Cite](papers/quantum-information-and-algorithms/surface-code-signs/#cite-this-paper) |
| [**Why forgetting limits the advantage of quantum memory**](papers/quantum-dynamics-and-learning/price-of-forgetting/)<br><sub>Theory paper · 19 Dec 2026</sub> | A quantum device that always forgets its distant past can be replaced by a classical one that stores only recent inputs and outputs. A purpose-built example still needs exponentially less memory than any classical one, but it forgets extremely slowly. | [**PDF**](papers/quantum-dynamics-and-learning/price-of-forgetting/paper.pdf)<br>[LaTeX](papers/quantum-dynamics-and-learning/price-of-forgetting/paper.tex)<br>[Cite](papers/quantum-dynamics-and-learning/price-of-forgetting/#cite-this-paper) |
| [**The classical memory cost of barely beating a guess**](papers/quantum-information-and-algorithms/quadratic-memory/)<br><sub>Theory note · 4 Dec 2026</sub> | In one prediction game, an ideal quantum memory answers correctly every time. A classical memory must be much larger to keep even a small but clear edge over guessing, so tolerating more mistakes does not close the gap. | [**PDF**](papers/quantum-information-and-algorithms/quadratic-memory/proof.pdf)<br>[LaTeX](papers/quantum-information-and-algorithms/quadratic-memory/proof.tex)<br>[Cite](papers/quantum-information-and-algorithms/quadratic-memory/#cite-this-paper) |
| [**How many bits does it take to match a quantum experiment?**](papers/quantum-information-and-algorithms/clifford-cross-entropy/)<br><sub>Benchmark analysis · 4 Dec 2026</sub> | In a published experiment, a few qubits replaced a much longer message made of ordinary bits. This analysis proves that the ordinary message must be even longer than the experiment’s authors had shown. | [**PDF**](papers/quantum-information-and-algorithms/clifford-cross-entropy/proof.pdf)<br>[LaTeX](papers/quantum-information-and-algorithms/clifford-cross-entropy/proof.tex)<br>[Cite](papers/quantum-information-and-algorithms/clifford-cross-entropy/#cite-this-paper) |

[Browse by topic](papers/)

## Cite a paper

Every paper has its own [release](https://github.com/eybmits/research-marginalia/releases) with a version number and the PDF, so a citation keeps pointing to the same text. The section "Cite this paper" on each page has a ready reference and a BibTeX entry. To cite the whole collection, use "Cite this repository" in the sidebar.

The papers are not peer reviewed unless their page says so.

## Publish a note

Start with the [research note template](templates/research-note/). It includes the LaTeX source, a PDF build command and a short format for the catalog entry.

I collect mathematical proofs, counterexamples, and Lean formalizations in the companion repository [**Theorems and Proofs**](https://github.com/eybmits/proofs-in-passing#readme).
