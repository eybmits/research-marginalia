# Research log

This page documents how the [paper](README.md) came about, which claims changed on the way, what was checked, and what was not. The work was done on 22 and 23 December 2026 with Claude (Anthropic), in sessions directed by Markus Baumann. The project is finished and is not being developed further.

## How the result developed

1. **One random unitary.** The starting point was a reservoir that repeats one Haar-random unitary and takes one input bit per step. Its input histories lead to nearly orthogonal states, so a classical replacement has to store almost one bit per input bit. This is now Theorem 4. A fully random unitary takes exponentially many gates, which raised the question of whether a simpler circuit has the same property.
2. **One T gate.** Clifford circuits are cheap to replace. In simulations with 6 to 10 qubits, a typical Clifford circuit with one added T gate separated input histories about as well as a random unitary.
3. **First proof.** It needed a mixing condition that only 6 of 22 small circuits met. That condition turned out to hold only for about a third of all circuits, so it could not explain typical behaviour.
4. **Second proof.** The repeated circuit can rebuild its own T gate from its steps and kicks. This gave Theorem 1, and with a count of random symplectic matrices Theorem 2. The memory bound still lost a factor for every spectator qubit: about $9\times10^{15}$ bits at 60 qubits.
5. **Final version.** Comparing the driven state directly with a random state of all qubits removed that factor. The bound at 60 qubits became about $2^{60}\approx1.15\times10^{18}$ bits, equal to the cost of random states to leading order.

## Claims that were corrected

- **Title.** An early title said that the cost *is* the entropy of the input. That is true for uniformly random bits but not in general. If one series occurs half of the time, one bit already gives a mean fidelity of one half.
- **"Continuous" and "expensive".** A draft said that every circuit outside the cheap cases is expensive. Free-fermion circuits are a counterexample. The theorems were not affected, and the paper now says so.
- **Case condition.** An early version of the memory theorem lacked the condition that excludes the cheap cases, so it was false as stated.
- **Credit.** An early draft attributed the exact test used here to the 12-qubit experiment of Kretschmer and colleagues. That experiment used random Clifford measurements. The version with fully random measurements is a theoretical variant in the same paper.
- **Decay rates.** The Letter first misstated how fast the overlap excess falls in the simulations. `fit_decay.py` reproduces the corrected values.

## Reviews

All reviewers were AI systems working separately from the author sessions. **No human expert has checked the proofs.**

| Review | Scope | Outcome |
| --- | --- | --- |
| Two reviewers, first round | Theorems 1 and 2 and the earlier memory bound, with their own code | One missing condition (see above). No other error found. They proposed a proof for the commuting case and sharper bounds. |
| One reviewer, second round | The new and changed proofs | No error found. Wording fixes. |
| One reviewer of the final memory theorem | Every step of the proof of Theorem 3, with separate tests | No error that breaks a statement. Small gaps, all closed. |
| One reviewer of the Letter | Presentation, constants, relation to earlier work | Major revision. The main criticism was that no bound on the growth rate is known. All points were addressed, but the revised text was not reviewed again. |

Not checked by any reviewer: the cited theorems themselves. The final reviewer took Theorems 1 and 2, the linear growth and Theorem 4 as given. Theorems 1 and 2 had been checked in the earlier rounds.

## Routes that were dropped

- **Mixing condition for the group.** It holds for too few circuits (see step 3).
- **Unitary designs of fixed order.** They give only about $kn$ bits for order $k$. The bound needs moments whose order is comparable to the dimension $2^n$, which is why the continuous group matters.
- **A time scale from the group argument.** It describes only the limit of long series. The spectral-gap theorem gives a positive rate, but not its size.
- **Second moments as evidence for the rate.** The simulated decay does not slow down between 6 and 10 qubits. It bounds the rate only from above, so it does not settle the question.

## Open questions

1. How does the growth rate $\gamma$ depend on the number of qubits?
2. Does the cost also grow linearly for circuits that do not generate all unitaries?
3. How much more memory does a machine need that must update its memory step by step?
4. Which other fixed circuits have an expensive memory?

[← Back to the paper](README.md)
