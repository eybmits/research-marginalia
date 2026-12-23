# <img src="assets/exploratory-research.png" alt="Exploratory Research" width="100%">

I collect short papers on questions that arise during larger research projects. Each paper explains what I tried, what the evidence shows and where the result applies.

## Paper catalog

| Paper | Main finding | Files |
| :--- | :--- | :---: |
| [**One T gate per step makes a quantum memory exponentially costly to replace**](papers/quantum-dynamics-and-learning/one-t-gate-memory/)<br><sub>Theory paper · 23 Dec 2026 · [What else was tried](papers/quantum-dynamics-and-learning/one-t-gate-memory/RESEARCH_LOG.md)</sub> | A repeated Clifford circuit on *n* qubits can be replaced by *n* classical bits and a step counter. With **one T gate per step**, almost every such circuit eventually costs about as much as **random quantum states, of order 2ⁿ bits**. The series must be exponentially long. | [**PDF**](papers/quantum-dynamics-and-learning/one-t-gate-memory/paper.pdf)<br>[LaTeX](papers/quantum-dynamics-and-learning/one-t-gate-memory/paper.tex)<br>[Cite](papers/quantum-dynamics-and-learning/one-t-gate-memory/#cite-this-paper) |
| [**How much classical memory is a noisy quantum memory worth?**](papers/quantum-dynamics-and-learning/noisy-quantum-memory/)<br><sub>Theory paper · 23 Dec 2026 · [What else was tried](papers/quantum-dynamics-and-learning/noisy-quantum-memory/RESEARCH_LOG.md)</sub> | A noisy memory of *n* qubits that loses a fraction *ε* of its signal per step is worth about **(2ⁿ − 1) · log₂(1/ε) classical bits**. Benchmarks with independent random inputs cannot show an exponential saving unless the reservoir remembers for exponentially many steps. | [**PDF**](papers/quantum-dynamics-and-learning/noisy-quantum-memory/paper.pdf)<br>[LaTeX](papers/quantum-dynamics-and-learning/noisy-quantum-memory/paper.tex)<br>[Cite](papers/quantum-dynamics-and-learning/noisy-quantum-memory/#cite-this-paper) |
| [**Exponential suppression of logical errors by changing surface-code stabilizer signs**](papers/quantum-information-and-algorithms/surface-code-signs/)<br><sub>Theory paper · 23 Dec 2026</sub> | For coherent single-qubit rotations combined with crosstalk, a fixed pattern of *X* gates around one waiting interval gives a gain that **grows exponentially with code distance**. At distance seven the logical error is **85 times smaller**. Simulations with ideal checks. | [**PDF**](papers/quantum-information-and-algorithms/surface-code-signs/paper.pdf)<br>[LaTeX](papers/quantum-information-and-algorithms/surface-code-signs/paper.tex)<br>[Cite](papers/quantum-information-and-algorithms/surface-code-signs/#cite-this-paper) |
| [**The price of forgetting: quantum memory advantage in reservoirs with fading memory**](papers/quantum-dynamics-and-learning/price-of-forgetting/)<br><sub>Theory paper · 19 Dec 2026</sub> | For stabilizer reservoirs that forget their initial state, classical simulation needs at most **quadratic memory** in the qubit count. A non-stabilizer example needs **exponential memory** and takes exponentially long to forget. | [**PDF**](papers/quantum-dynamics-and-learning/price-of-forgetting/paper.pdf)<br>[LaTeX](papers/quantum-dynamics-and-learning/price-of-forgetting/paper.tex)<br>[Cite](papers/quantum-dynamics-and-learning/price-of-forgetting/#cite-this-paper) |
| [**Classical memory at small bias for quadratic directional derivatives**](papers/quantum-information-and-algorithms/quadratic-memory/)<br><sub>Theory note · 4 Dec 2026</sub> | For the 98-qubit task, a classical one-way protocol needs at least **844 bits** to reach 62.5% average success. | [**PDF**](papers/quantum-information-and-algorithms/quadratic-memory/proof.pdf)<br>[LaTeX](papers/quantum-information-and-algorithms/quadratic-memory/proof.tex)<br>[Cite](papers/quantum-information-and-algorithms/quadratic-memory/#cite-this-paper) |
| [**How many classical bits does a 12-qubit cross-entropy score require?**](papers/quantum-information-and-algorithms/clifford-cross-entropy/)<br><sub>Benchmark analysis · 4 Dec 2026</sub> | A fixed-width classical message needs at least **107 bits** for a mean score of 0.362 and **133 bits** for 0.427. | [**PDF**](papers/quantum-information-and-algorithms/clifford-cross-entropy/proof.pdf)<br>[LaTeX](papers/quantum-information-and-algorithms/clifford-cross-entropy/proof.tex)<br>[Cite](papers/quantum-information-and-algorithms/clifford-cross-entropy/#cite-this-paper) |

[Browse by topic](papers/)

## Cite a paper

Every paper has its own [release](https://github.com/eybmits/research-marginalia/releases) with a version number and the PDF, so a citation keeps pointing to the same text. The section "Cite this paper" on each page has a ready reference and a BibTeX entry. To cite the whole collection, use "Cite this repository" in the sidebar.

The papers are not peer reviewed unless their page says so.

## Publish a note

Start with the [research note template](templates/research-note/). It includes the LaTeX source, a PDF build command and a short format for the catalog entry.

I collect mathematical proofs, counterexamples, and Lean formalizations in the companion repository [**Theorems and Proofs**](https://github.com/eybmits/proofs-in-passing#readme).
