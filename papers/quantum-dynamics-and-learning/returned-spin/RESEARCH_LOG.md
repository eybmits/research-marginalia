# What else was tried

This is the record of the study behind [Returned spin reveals quantum memory](README.md). The work was done in December 2026 and is finished. It began with a different goal: a simple, general law for the memory of quantum reservoir computers, broader than the [emergent recursive kernel](https://arxiv.org/abs/2610.34430) found for random dynamics. The paper is what was left after most ideas turned out to be known, false or too narrow.

Everything below is a working result by Claude (Anthropic) and **has not been checked by a human expert**. Three directions have their own [notes](notes/). For the others the proofs are not part of this repository, so please treat those entries as leads, not as citable results.

## How the paper came about

1. A broad search by about 35 AI agents looked for a general law of memory. None of its candidates survived hostile review.
2. A follow-up on conserved quantities asked what a hidden environment is forced to reveal. This moved the question from reservoirs to environments that can only be probed from outside.
3. One attempt to measure a hidden bath led to a limit on the echoes of a classical memory: their squared strengths, summed over all delays that reach one output, are at most 1.
4. While writing this up, a simpler and stronger limit appeared, now Theorem 1. It replaced the earlier one.
5. A review confirmed the theorems and corrected the claims around them.

## Results that are not in the paper

| Direction | Outcome |
| --- | --- |
| Kernel as playback ([note](notes/playback/note.pdf)) | An exact identity for any reservoir with independent inputs and a full-rank steady state. Its ingredients, the Petz map and Onsager reciprocity, are known. |
| Conserved charge and memory time ([note](notes/playback/note.pdf)) | A conserved charge stays in a reservoir of $n$ identical qubits for exactly $n$ steps on average. This is Kac's lemma in a new setting. |
| Dephasing makes old memory visible ([note](notes/playback/note.pdf)) | With dephasing, slowly forgotten memory cannot hide from the discarded qubits. Close to the statement that dephasing destroys coherences. |
| Price of seeing a hidden memory ([note](notes/playback/note.pdf)) | Copies of a hidden memory are exponentially expensive to test when its basis is unknown. A probe signal, if there is one, is cheap at any size. |
| What must be revealed ([note](notes/conservation/note.pdf)) | A conserved charge must come back. Proofs not independently checked. |
| Heat capacity from a probe ([note](notes/heat-capacity/note.pdf)) | Exact when energy is conserved at every contact. An error bound for realistic couplings was not found. |
| Memory and dissipation in classical media | In a Markov medium without inertia, coherence or an external clock, reading many past inputs separately requires irreversibility. Two AI reviewers re-derived the bound. Its translation into total entropy production is not proved. |
| Do chaotic chains stop gaining memories with size? | From 12 to 16 qubits, a chaotic circuit gains 0.56 readable inputs and the same gates without the fields that cause chaos gain 4.66. The limit for passing was fixed beforehand. A second chaotic chain, with a conserved charge, passed only narrowly and had not levelled off. No proof. |

## What failed or stayed small

| Direction | Outcome |
| --- | --- |
| Average memory equals the purity of the discarded qubits | An exact identity for the average, but it misses the memories that inputs write when the dynamics scrambles weakly. |
| A single formula for the number of readable inputs | Diffusion explains the slow growth with size, about 6 of 20 inputs. The rest has no formula. |
| Time-reversal symmetry as the source of the exponential saving | Wrong emphasis. A probe signal proves memory without any symmetry. Symmetry matters only for interpreting a silent probe. |
| A negative echo as proof of quantum memory | Classical variables that change sign under time reversal, such as momentum, can produce one too. |
| Heat capacity as a headline | The sum over delays is mathematically the same as warming the whole stream slightly, so it is ordinary calorimetry. |

## Claims that were withdrawn

- **"A classical memory returns at most half of the spin it absorbs."** False without the noise term. A copied record returns 91% in an explicit example.
- **"The returned spin tolerates 40 times more noise than any single-delay test for ten hidden spins."** True only for a single delay used alone. With selection on all other outputs the factor is 4.5.
- **"A 50-fold noise advantage at weak contact."** This concerns noise inside the memory, not readout errors.
- **"Chaotic dynamics makes the hidden part of old memories vanish."** False. In noiseless structureless chaos about half stays hidden.
- **"Chaos stops a bigger reservoir from remembering more."** Too strong. The integrable circuit follows the same pattern at old ages, so the way information travels matters, not chaos as such. [Engineered circuits](https://arxiv.org/abs/2607.29219) can hold exponentially many inputs.

## Not completed

- A second review of the corrected text of the paper.
- An independent check of the proofs in the [conservation note](notes/conservation/note.pdf). The AI system's automated safety filter stopped it.
- Any test on hardware or on published data.
- A complete literature search. The searches were limited, and many cited papers were read only in part.
