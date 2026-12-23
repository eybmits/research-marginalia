# What else was tried

This is the record of the study behind [How much classical memory is a noisy quantum memory worth?](README.md). The work was done in December 2026 and is finished. The goal was a quantum advantage for quantum reservoir computing. About 80 directions were tried. The paper contains the ones that held up and fit together.

Everything below is a working result by Claude (Anthropic) and **has not been checked by a human expert**. The working notes with the proofs of results outside the paper are not part of this repository, so please treat those entries as leads, not as citable results.

## How the paper came about

1. One qubit driven by random rotations was compared with a classical machine of $K$ states. The classical cost grows like $1/\varepsilon$ when the inputs do not commute, and like $1/\sqrt\varepsilon$ for rotations about a single axis.
2. The result was extended to $n$ qubits. An early exact formula was wrong. The tail inequality (Theorem 4) then gave the law up to about one bit.
3. A literature check found the same limits for a single use of the memory in [arXiv:2611.26126](https://arxiv.org/abs/2611.26126). What remained new was the cost at every step of repeated use.
4. A trained learner was added, so that the statement covers learning and counts the learner's own memory.
5. A search for a bigger target led to the question of whether standard benchmarks can show the advantage. For independent inputs and normal memory times they cannot.

## Results that are not in the paper

| Direction | Outcome |
| --- | --- |
| Memory time as the limit | A reservoir that forgets within $\tau$ steps has an advantage of at most order $\tau$. Largely implied by known work, and never reviewed. |
| Which reservoirs are covered | For gates from a symmetry group, the worth is set by the dimension of the smallest orbit. Free fermions are worth a number of bits linear in $n$, not exponential. |
| Exact constants for one qubit | The best $K$-state memory corresponds to the best $K$ points on a sphere. |
| Reservoirs measured at every step | Only a quadratic advantage, about $n^2/4$ bits for $n$ qubits. |
| Discarding flagged runs | Discarding can raise the worth among the runs that are kept. Averaging methods of error mitigation cannot. |
| Realistic noise | The law still holds when $\varepsilon$ is replaced by the average loss per step. |
| Slow drive | If each input turns the qubit only slightly, a classical machine without a clock and below a threshold size gains nothing over one that ignores the input. |
| Testing quantum states | A lower bound on the number of copies follows from Theorem 4. Whether it is already known was not settled. |
| Pure mathematics | A proof draft for part of a [2021 conjecture by Graczyk and Sawyer](https://arxiv.org/abs/2012.12022) on spherical functions: the lower bound for every root system, and both bounds for types A, B and C. It is unrelated to quantum advantage. |

## What failed or stayed small

| Direction | Outcome |
| --- | --- |
| Ordinary forgetting reservoirs | At equal memory time, a well-chosen classical network does about as well. |
| Replaying an input many times | The input then has to be stored, and that storage cancels the memory advantage. |
| More qubits in a chaotic reservoir | They add nothing. This was already published in [arXiv:2610.34430](https://arxiv.org/abs/2610.34430). |
| Reservoirs near the edge of chaos | The idea that the edge only helps because of how inputs are usually written mostly failed. The edge still wins at combining inputs and at recall with few measurements. |
| Conserved charge as a resource | Memory lasts longer, but a simple classical machine with six bits did better on every task tried. |
| Light, spin ensembles and atom clouds | No practical gain found. |
| Sensing weak signals, controllers | Gains are at most a square root, or disappear when the classical memory can be read freely. |
| Built-in error protection | At the sizes studied, a protected qubit was never worth the physical qubits it uses. The break-even point is an estimate of 200 to 250 qubits at a gate error of about 0.03%. |
| Many T gates | "Exponential as soon as magic beats noise" is false. The memory cost grows only linearly beyond the threshold. |
| Running-time advantage | Nothing new. Most of the question is settled by known results. |

## Claims that were withdrawn

- **"Published benchmarking data already show an 11-bit advantage."** The control computer remembers software phases between gates, which counts as extra memory.
- **"Small classical memories are useless when each input turns the qubit only slightly."** A better classical code disproves this in its first form.
- **"Slow forgetting with a conserved charge lasts for about $n^2$ steps."** This is a diffusion estimate. The proof covers $j\le n/2-1$.

## Not completed

These directions were stopped by the AI system's automated safety filter before they gave a result. They remain open:

- many small blocks of qubits at constant noise per qubit
- a natural time-series task
- cheaper gates for the two-qubit test
- memories that combine qubits and classical bits
- classical machines that may read the input more than once
- a sharper limit from standard benchmarking runs
- reservoirs that are both useful and hard to copy
- a literature check of the copy bound for testing quantum states
- a second AI review of the memory-time result

The case of exponentially long memory times, [open question 1](README.md#open-questions), was planned as the next step and never started.
