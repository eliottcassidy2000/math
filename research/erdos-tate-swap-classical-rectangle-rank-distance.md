# A model-matched swap obstruction: classical transcripts and permutation rank distance

The proposed Tate argument does not merely lower-bound an ordinary blackboard protocol. In the [primary manuscript, Steps 3–4 and the swap lemma](https://github.com/openai/math/blob/main/preprints/The-Tate-conjecture-for-divisors-in-positive-characteristic-December-19-2026/build/main.tex), the geometric construction supplies approximate controlled additions and then an exchange of two registers. The prohibited approximation is measured in **relative matrix rank**; operations are linear blocks, and the proof handles closure. The manuscript points out why a one-fibre dimension argument is insufficient: a perturbation of relative rank 1/N can erase an entire N-dimensional fibre obtained by fixing one input basis vector.

Here is a narrow bridge that is exact in its own models. It complements the [ordered tournament communication comparison](https://github.com/eliottcassidy2000/math/blob/3439be7e2d5347a04c76ef508ddca9e9e75d2917/research/euler-chan-pak-ordered-communication-kraft-registers.md), where changing visibility changes the cost of the same one-bit task.

## Classical exchange

Alice and Bob hold independent uniform labels x,y in [N] and must each recover the other's label. A deterministic interactive protocol uses at most c total bits, with no free timing information. For each leaf rectangle A×B, Alice's output is a function of her own x and the transcript, and Bob's a function of his own y and the transcript. The successful pairs inside this rectangle are a matching: no two share x or y. Hence the number of successes there is at most min(|A|,|B|), and thus at most sqrt(|A||B|).

The rectangles partition [N]×[N]. Cauchy–Schwarz gives overall success at most 2^(c/2)/N. The same bound holds for randomized protocols with a worst-case c-bit cap by fixing all random tapes and averaging. Therefore achieving joint success at least 1−ε on uniform pairs requires
```
c ≥ 2 log₂ N + 2 log₂(1−ε).
```
For N a power of two and even c=2k with 0≤k≤log₂ N, this uniform-success bound is sharp. Each side sends the k-bit class of its input under an equal partition. Within each class pair they use inverse bijections between the two classes as their guesses, so exactly one pair per row and column is correct. In particular exact exchange costs 2 log₂ N, although the output labels need not be public.

## What rank error means for a classical permutation

Suppose, in addition, a deterministic protocol computes a **permutation** P of the N² basis labels, with component outputs private as above. Regard P and the ideal swap S as permutation matrices over any field. Define relative rank error δ=rank(P−S)/N². The permutation S^(-1)P decomposes into cycles. A cycle of length l contributes l−1 to rank(I−S^(-1)P), over every characteristic: its fixed space consists exactly of constant coordinates on that cycle. The same cycle contributes l to the number of incorrect pairs for l≥2. Hence the fraction of incorrect pairs is at most 2δ, and the factor two is sharp for disjoint transpositions. For δ<1/2 the exact classical bound implies
```
c ≥ 2 log₂ N + 2 log₂(1−2δ).
```

The extra permutation hypothesis is essential to this deduction. A general linear block operator need not have basis-label outputs, and rank error is not a probability of failure for such an operator. Even algebraically, error concentrated on a single input fibre can invalidate a proof based on that fibre alone. The Tate manuscript uses a stronger spectral-functional argument precisely for that regime. Neither the elementary exchange estimate nor the exact terminal-register protocol supplies the geometric reduction or proves Chan–Pak coverage.
