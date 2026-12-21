# <img src="assets/exploratory-research.png" alt="Exploratory Research" width="100%">

I collect short papers on questions that arise during larger research projects. Each paper explains what I tried, what the evidence shows and where the result applies.

## Paper catalog

| Paper | Main finding | Files |
| :--- | :--- | :---: |
| [**The price of forgetting: quantum memory advantage in reservoirs with fading memory**](https://github.com/eybmits/research-marginalia/tree/f940080e9c40684097376e0702d72417e08a47f7/papers/quantum-dynamics-and-learning/price-of-forgetting)<br><sub>Theory paper · 19 Dec 2026 · [Branch version](https://github.com/eybmits/research-marginalia/tree/claude/price-of-forgetting/papers/quantum-dynamics-and-learning/price-of-forgetting)</sub> | For stabilizer reservoirs that forget their initial state, classical simulation needs at most **quadratic memory** in the qubit count. A non-stabilizer example needs **exponential memory** and takes exponentially long to forget. | [**PDF**](https://github.com/eybmits/research-marginalia/blob/f940080e9c40684097376e0702d72417e08a47f7/papers/quantum-dynamics-and-learning/price-of-forgetting/paper.pdf)<br>[LaTeX](https://github.com/eybmits/research-marginalia/blob/f940080e9c40684097376e0702d72417e08a47f7/papers/quantum-dynamics-and-learning/price-of-forgetting/paper.tex) |
| [**Classical memory at small bias for quadratic directional derivatives**](papers/quantum-information-and-algorithms/quadratic-memory/)<br><sub>Theory note · 4 Dec 2026</sub> | For the 98-qubit task, a classical one-way protocol needs at least **844 bits** to reach 62.5% average success. | [**PDF**](papers/quantum-information-and-algorithms/quadratic-memory/proof.pdf)<br>[LaTeX](papers/quantum-information-and-algorithms/quadratic-memory/proof.tex) |
| [**How many classical bits does a 12-qubit cross-entropy score require?**](papers/quantum-information-and-algorithms/clifford-cross-entropy/)<br><sub>Benchmark analysis · 4 Dec 2026</sub> | A fixed-width classical message needs at least **107 bits** for a mean score of 0.362 and **133 bits** for 0.427. | [**PDF**](papers/quantum-information-and-algorithms/clifford-cross-entropy/proof.pdf)<br>[LaTeX](papers/quantum-information-and-algorithms/clifford-cross-entropy/proof.tex) |

[Browse by topic](papers/)

## Publish a note

Start with the [research note template](templates/research-note/). It includes the LaTeX source, a PDF build command and a short format for the catalog entry.

I collect mathematical proofs, counterexamples, and Lean formalizations in the companion repository [**Theorems and Proofs**](https://github.com/eybmits/proofs-in-passing#readme).
