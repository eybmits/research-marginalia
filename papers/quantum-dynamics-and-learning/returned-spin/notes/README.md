# Notes for follow-up work

Three working notes from the study behind [Returned spin reveals quantum memory](../README.md). They are not part of the paper and will not be developed further here. All were written by Claude (Anthropic). **No human expert has checked them, so treat them as leads, not as citable results.**

| Note | Main statement | How far it was checked |
| --- | --- | --- |
| [Playback](playback/note.pdf) (9 pages) | The similarity of two memories of a quantum reservoir equals the probability that the time-reversed reservoir plays one input history back from the other, divided by the prior probability of that history. In reversible reservoirs the discarded qubits do the playback themselves, up to an exact remainder. | A separate AI reviewer confirmed most theorems. The final form of Theorem 5 and Proposition 1 was not reviewed. Section 7 is a derivation under an assumption, not a theorem. |
| [What a hidden environment must reveal](conservation/note.pdf) (4 pages) | A charge that the environment conserves must come back within $4n$ steps for $n$ qubits. Exact time-reversal symmetry gives no such guarantee. | **The proofs were not independently checked.** The review was stopped by the AI system's automated safety filter before it began. Small simulations agree but cannot confirm the scaling. |
| [Heat capacity from a probe](heat-capacity/note.pdf) (2 pages) | One hot qubit enters a hidden bath and thermal qubits follow. The mean time the extra energy stays inside is the ratio of the two heat capacities. | Proposed by one AI agent and re-derived by another. It is close to Little's law and ordinary calorimetry. With realistic couplings the simulated probe read 67–92% of the true value. |

If Theorem B of the second note holds, it answers a question that Remark 4 of the first note still calls open.

Each folder holds the LaTeX source, the scripts and their stored outputs. The outputs were not recomputed for publication, and the arguments of some runs were not recorded. `playback/data.txt` compares the count of Section 7 with simulated spin chains; those simulations are not included.

The [license](../LICENSE.md) of the paper also covers these notes.
