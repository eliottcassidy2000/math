# Chan–Pak cycle strips: static log read, clock read, and integral obstruction

**Conditional only for the static prime-log read.** The marked clock separation and integral obstruction below are unconditional. This does not construct a vector bundle or an absolute shtuka.

## A marked version of the odd-cycle side

For the Chan–Pak Hamilton-count program, use [Grinberg–Stanley, Theorem 1.39 and §7](https://arxiv.org/pdf/2307.05569#page=44), reverse each nontrivial cycle independently in the signed permutation sum. An even cycle cancels between its two directions, and each odd nontrivial cycle contributes a factor 2. This yields their cycle-length power-sum expansion; setting the length variables to 1 gives the Hamilton-path count. Modulo 4, the only terms that remain come from the identity and a single odd cycle. This mechanism retains unordered edge weights: reversing a cycle leaves the product of its unordered-edge tags unchanged. It need not retain directed-edge weights.

On one fixed marked vertex set give each unordered edge e a variable X_e and record the multiaffine polynomial
```
F_T(X) = sum over disjoint odd-cycle families C of 2^|C| * product_{e in C} X_e .
```
Here cycles have length >=3, and unused vertices are fixed points. This is the marked version of the *cycle-side* specialization, not a claim that the ordinary edge-weighted Hamilton-path polynomial equals it. At X=1 it gives the Hamilton-path count. Coefficientwise (F_T-1)/2 modulo 2 recovers each marked odd-cycle support. A nonempty union of disjoint cycles uniquely splits into its undirected components, and each such component has at most one compatible directed orientation in a fixed tournament. Thus no two possible families give the same monomial on one board. The read forgets global converse, and not just that: any transitive board has F=1 even with fixed vertex marks.

For a concrete gain over Hamilton counts take 1→2→3→1 and let 4 dominate them. Move the source from 4 to 3 by swapping these labels. Both boards have three Hamilton paths, but the two cycle polynomials have different monomials, X12 X13 X23 versus X12 X14 X24. The labels are part of the probe, not an invariant of the unlabeled tournament.

## Two exact ways to use prime tags

Stamp each e with its own rational prime p_e. The L_e=log p_e are Q-linearly independent by exponentiating a relation after clearing denominators and applying unique factorization. By the [transcendence degree formulation of Schanuel](https://arxiv.org/pdf/math/9805045#page=4), since exp(L_e) are algebraic, the L_e would be algebraically independent. **Conditional:** one exact value F_T((L_e)_e) separates all the marked odd-cycle ledgers, and any exact equality between two products of these scalar reads implies the corresponding formal polynomial identity. This does not recover the marked data from the unweighted count, or provide an effective precision bound at the static log point.

**Unconditional clock alternative:** tag by X_e=p_e^(-t). Each monomial gives exp(-t log m) for a different integer m, the product of its tagged edges. Distinct exponents give linearly independent functions (use derivatives at zero and a Vandermonde matrix). If a difference has h nonzero monomials, its first h derivatives at zero already separate it. Even a single effectively chosen integer time suffices on a bounded class. Put W=product p_e and clear the denominator W^k at t=k. The resulting difference is sum c_m (W/m)^k with distinct integer bases. If C bounds the sum of absolute coefficients, k>W log C makes the leading nonzero base dominate all others, since each smaller base is at most (1-1/W) times the largest. For n vertices one may use C=2n!: the sum of coefficients of each F is the number of directed Hamilton paths and hence at most n!. This explains where an exact formal certificate is possible without Schanuel and why a natural time-zero logarithmic substitution is a different question.

## Why integral gluing remains separate

Even complete rational conjugacy data can miss an integral seam. Consider the rank-two lattices with endomorphisms
```
A = [[1,0],[0,3]],   B = [[1,1],[0,3]].
```
Distinct eigenvalues give conjugacy over Q and both have trace 1+3^k on the k-th power for every k. But mod 2, A is scalar and B is not. So no conjugacy can carry the lattices by a unimodular map. More precisely, solving A P = P B gives P=[[-2b,b],[0,d]]; its determinant is always even. Local conjugacies exist outside 2 (since 2 is invertible). If both maps must be integral automorphisms, replace the eigenvalue 3 by -1 in both A and B: the same mod-2 obstruction holds and the intertwiner now has P=[[2b,b],[0,d]]. This is a minimal example of the kind of unit or lattice condition no log-separation statement supplies. An exact read that includes the entrywise marked obstruction can detect it; a read that factors through the rational conjugacy class never can.

[Scholze, Lecture IX](https://people.mpim-bonn.mpg.de/scholze/Gestalten.pdf#page=86) constructs a Frobenius flow with prime periods log p and explicitly distinguishes this from shtukas over Spec Z. The finite transfer here uses prime periods as distinct exponents to make coefficients of a *given* finite marked model visible. It does not provide descent, integral lattices or modification data at legs. The [October 4 difference-family archive](https://github.com/eliottcassidy2000/math/blob/19d7ce819733dbf4025359ac3f6ba07a45d78098/05-knowledge/results/difference_families_20261004.md) illustrates the same architectural distinction: composing displacements forgets a middle endpoint, while composing actual arrows requires a matching endpoint. The next geometric test should retain a lattice at each seam and ask for unit determinants over all prescribed local rings, not just compare real period traces.
