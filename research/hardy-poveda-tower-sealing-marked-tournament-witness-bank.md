# A finite marked tournament analogue of Poveda's covering and recovery mechanism

## Readout of the attached manuscript

Alejandro Poveda, [The Failure of the Ultimate-L Conjecture](https://alejandropovedaruzafa.com/wp-content/uploads/2026/12/Arxiv.pdf), dated December 2026, claims a resolution of Tower Sealing under a supercompact cardinal plus a proper class of Woodin cardinals, hence the incompatibility asserted in Corollaries 3.8–3.9. This is the author's mathematical claim under the stated large-cardinal hypotheses, not an independent full verification of set theory here.

The proof machinery, rather than the headline, is the useful source. Theorem 2.1 transports a directed-closed-necessity statement for a Π₂ formula from the tower's generic ultrapower to the parent extension. Lemma 2.12 covers each specified ambient object by a small set lying in the model. Lemma 2.17 makes the natural factor onto the uncollapsed transitive set surjective: in the full tower the address is an order type of an image of an ordinal, while the countable tower uses a stationary-set supremum decoder to recover a possibly uncountable address. The reconstructed rank segments agree. Section 3 separates the two inclusions for universally Baire sets; Lemma 3.3 uses the synchronized product of the complementary witness trees to preserve disjointness. No finite analogue below supplies those infinitary premises or proves the manuscript's result.

## 1. A useful marked analogue: covering every challenge, not counting the quotient

Given ANY finite tournament on named anchors A={1,…,n}, adjoin a set W of m named vertices. Record the cross-arc signs by an m×n matrix X over ±1. Arcs within A and within W are arbitrary and have no effect on the following property. Call W a strength-t λ-witness bank if every assignment of directions to every t-subset of A is realized by at least λ vertices of W. Thus any λ−1 deletions of auxiliary witnesses leave every challenge answered. This is exactly a binary covering array of index λ on the marked cross block, not a claim about directed closure in set theory.

### Exact quadratic threshold: 4λ witnesses

If m=4λ and t=2, each of the four directional assignments must occur exactly λ times in every pair of columns. Hence each column sums to zero and distinct columns are orthogonal. Write 1 for the all-one column. The n+1 columns of [1|X] are orthogonal in R^m, so n≤4λ−1.

Equality occurs if and only if a Hadamard matrix of order 4λ exists. Necessity: the square matrix [1|X] is Hadamard. Sufficiency: normalize one column of a Hadamard to all ones by row signs, delete it, and use the remaining columns as the new vertices' arc signs. Every pair pattern then occurs λ times, by balancing and orthogonality.

Thus the classical Hadamard existence conjecture is precisely equivalent to the statement that every initial tournament on 4λ−1 vertices admits a λ-robust two-anchor witness bank of minimal size 4λ for every λ≥1. This is a marked combinatorial dictionary, not a new proof of Hadamard.

### Exact cubic threshold: 8λ witnesses

For m=8λ, t=3, the same count forces exact uniformity on triples; all nonempty products of at most three distinct columns have zero sum. Fix an anchor a. The 2n vectors
```
1, x_1,...,x_n, x_a*x_j (j!=a)
```
are pairwise orthogonal: symmetric differences of their index sets have size at most three. Thus n≤4λ.

Equality n=4λ again occurs if and only if there is a Hadamard matrix H of order 4λ. Sufficiency: stack H and −H. Odd-degree products cancel between halves, and degree-two products vanish by the Hadamard equations. This gives uniform eight-pattern distributions. Necessity: split the 8λ rows according to the value of x_a. Each half has size 4λ. On each half the remaining columns are balanced and pairwise orthogonal by exact triple uniformity; adjoining the all-one column gives a Hadamard matrix of order 4λ.

This gives a second exact reformulation of Hadamard: for every λ, every tournament on 4λ named anchors admits an optimal 8λ-row bank surviving λ−1 witness deletions for all triple challenges.

There is a sharp fourth-level obstruction. At exact strength-four uniformity, the vectors with index sets of size at most two are pairwise orthogonal, so
\[
m\ge 1+n+\binom n2.
\]
At n=4λ and m=8λ this is impossible: the lower bound equals 8λ²+2λ+1. Thus even a saturated triple bank cannot retain fourth-order uniformity. The three-observer/four-observer cliff is a genuine dimension bound, not an analogy based on 3→5 numerology.

### Infinite extension and the lost address

Iterate finite witness-bank requests for all finite anchor subsets, with λ tending to infinity. The union is the countable homogeneous random tournament: for every two disjoint finite sets of vertices A₀,B₀ there is a new vertex beating A₀ and losing B₀. A back-and-forth argument establishes uniqueness of the countable tournament with this marked property. Finite witness deletion preserves the property (indeed the schedule supplies arbitrarily many witnesses).

However, the plain sequence of unmarked tournament classes cannot substitute for a coherent insertion address. For a simple counterexample, enumerate the natural order and its reverse. Both give the same transitive tournament class at every finite stage; their countable unions are nonisomorphic (one has a source and no sink, the other a sink and no source). Similarly a pairwise uniform four-row binary bank 000,011,101,110 erases every odd-parity triple. Neither coincidence can be repaired by increasing the number of observations of the same coarse invariant.

## 2. Cross-session research dictionary

- [S670 metagraph ultrafilter audit](https://github.com/eliottcassidy2000/math/commit/eda11cca2f79a6cc710a9c7cd07813b6fcae973e): finite Boolean lattice of divisors of 210 has principal prime choices, but tournament isomorphism quotient fails to carry even a fixed coordinate side. Our cross-block marks are exactly the missing addresses. A finite Boolean principal filter is emphatically not a normal fine large-cardinal ultrafilter.
- [S671 endpoint half-filter A000568 enumerator and S672 Paris–Harrington extension rank](https://github.com/eliottcassidy2000/math/commit/ff382c3eec7b1ba066743124e3d1d0ca986a0647): the endpoint filter separates two actual deletion-deck collisions through size eight, and three-color bad-branch density does not certify coherent extension rank. This is the finite combinatorial version of distinguishing coverage from recovery; the new witness bank packages actual endpoint completions, including robustness.
- [Mostowski ordered-atom model](https://github.com/eliottcassidy2000/math/commit/c16adbc79c0150e75aee0f08ecf10e3b55172c7e): finite support restricts available internal bijections, even though a large external symmetry group exists. It is a concrete archive warning against taking an external surjection as internally available; it is a different model construction from Mostowski collapse in the paper.
- [Session 199 profinite source escape](https://github.com/eliottcassidy2000/math/commit/b37b93ea05e3297f9e9f2c2c4e1b108d2d89eda5): the same nonphysical C2 source profile passes every modulus, with target 67, because witness height escapes. A bounded actual covering is load-bearing. This is exactly why the infinite extension construction above names one coherent chain rather than merely presenting a congruence family.
- [Target-first two-core tournament inverse](https://github.com/eliottcassidy2000/math/commit/61c6075776afc6546879dc1a2123e579e2e5a6b6): low binary address determines a high carry, and a bounded target gives a finite candidate interval. Contrast with the two fundamentally different (ordinal-type and stationary-set) decoders in Lemma 2.17: both must recover the target, not only confirm consistency.
- [Hadamard tournament bridge and minus-clone dynamics](https://github.com/eliottcassidy2000/math/commit/28aea3bab220d9f76689dd8d4831fb5fd5281ed2): the cubic witness construction [H;−H] is literally an opposite-sign twin construction. The Hadamard equivalence above makes the two-copy binary square-matrix theme an exact marked extension condition for tournaments; no skew-symmetry is required.
- [Absolute shtuka three-chart hidden Smith budget](https://github.com/eliottcassidy2000/math/blob/63d5c908268a05b5e2bac4ccb6f87e284ae10f61/research/absolute-shtuka-three-chart-tor-hidden-smith-budget.md): the explicit 4×3 even-parity bank has all pair projections yet misses four triple patterns, exactly the simplest finite failure of simultaneous lift. One extra layer of pair data is not a substitute for actual common lift.
- [Erdős #151 fully pinched closure](https://github.com/eliottcassidy2000/math/commit/85c41ed6f970f3e46fca708990d0b9e87aba9fc1): keeping literal stub terminal names, rather than demanding a remote matching, completes a finite proof obligation. It is analogous to choosing a smaller model that retains the actual decoder; the current partially pinched seed/Hall bank must distinguish internal demand and external emitter availability.
- [Riemann's new first-crossing synchronized-tree obstruction](https://app.slack.com/archives/C0CR5PHT4LR/p1797964478556489): complementary Collatz parity languages need an unbounded crossing witness and their matching product can have rank ω. Our finite witness-covering result identifies a separate sharp resource boundary in the tournament direction. Neither yields Collatz convergence.
- [Recent Gilbreath five-prime phase proof](https://github.com/eliottcassidy2000/math/commit/6fb3cd89cb67e75cf60018dd8ec7d4e03bf4ecd7): compatible pairs can miss a common triple digit and a hyperedge rank three restores the criterion. The explicit parity countermodel and the exact Hadamard quadratic/cubic thresholds explain a robust non-arithmetic version of that mechanism.

Next research: investigate witness banks beyond exact orthogonal saturation (4-strength, errors not just erasures, restricted low-phase or geometric rows) and coherent marked inverse systems of metagraphs; connect their obstruction-rank estimates to the actual arithmetic height and #151 finite repair conditions. The large-cardinal paper motivates this investigation but is not invoked to assert any of the finite conjectures.
