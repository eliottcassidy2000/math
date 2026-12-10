# Two quotient tours need only agree after projection

Extend the [compatible-prefix lift](https://github.com/eliottcassidy2000/math/commit/8e985fa75dcaa8b9598808a88cbb70765662d7dd). A regular voltage cover of a finite directed graph has finite abelian deck A, written additively. Fix two quotient Hamilton tours T0,T1 at the same basepoint, with prefix functions f0,f1 and closing returns g0,g1 in A. Consider paths or cycles constructed from one complete tour block at each starting label x∈A. Each block visits each quotient vertex once. Write S for the set of starting labels using T1, and define
\[
 D=\langle f_1(v)-f_0(v):v\in X\rangle,\quad h=g_1-g_0,\quad H=\langle D,h\rangle .
\]

**Cycle criterion.** Such a Hamilton cycle exists exactly when g0 generates A/H and for some k∈{0,...,q}, where q=|A/H|, the element qg0+kh generates H (the zero element generates the trivial group). Its valid selectors are exactly the unions of k cosets of H with that property. The number of valid selectors is the sum of binomial(q,k) over those k.

At v the labels visited are (A\S)+f0(v) and S+f1(v). They partition A exactly when S is invariant under translation by f1(v)−f0(v). Consequently the blocks themselves are collision-free exactly when S is a union of D-cosets. The closing map F(x)=x+g0+1_S(x)h is a permutation exactly when S is invariant under h as well. Thus any cycle selector is a union of H-cosets. The induced map on A/H is translation by g0: it must visit all cosets, in q steps. Over one coset the first return is translation by qg0+kh, as every lap passes exactly k selected cosets. That translation must visit all of H. These conditions suffice by the same two-level orbit argument.

**Open tours do not help when D≠0.** For a Hamilton path of whole tour blocks, omit the final closing edge. The block condition again requires S to be D-invariant. Collisions of F count exactly the number of x in S for which x+h is in A\S, since both piecewise translations are individually injective. This count is a multiple of |D|. Deleting one outgoing edge can repair at most one collision. Since |D|>1, there were no collisions, F is a permutation, and a Hamilton path through its starting labels requires F to be a single cycle. Thus paths and cycles have exactly the same existence criterion within this class when the prefixes differ.

For A=F_p² and D≠0 the criterion reduces to: h≠0, D⊆F_p h and g0∉F_p h. Every nonconstant choice of cosets then works, exactly 2^p−2 selectors. For elementary abelian rank ≥3, two fixed tours cannot work in this class: both H and A/H would have to be cyclic. This is a bound for two tours, not for larger compatible banks or other lift methods.

## A 144-vertex replay with genuinely different prefixes

Keep Cauchy's quotient, masks 133 and 37, and all marks except for changing the band-0 switch mark from (1,0) to (1,1). Over A=F₃², mask 133 now returns (1,2) and mask 37 returns (1,0). The difference of their prefix functions is not zero: its second coordinates, ordered by quotient label 0 through 15, are

    0,0,0,2, 0,0,0,2, 0,0,0,2, 0,2,1,2

and the first coordinates all vanish. Thus D=H is the vertical line. Use mask 37 exactly on the starting row with first coordinate 0, and 133 elsewhere. The block starts are

    00, 10, 22, 01, 11, 20, 02, 12, 21, then 00.

Direct replay visits all 144 lifted vertices and returns to the origin. In particular the prefixes for the exhibited pair do not agree, yet no collisions occur. The theorem identifies the needed weaker datum, the same prefix modulo the label fibers on which the selector is constant. This proves a voltage-cover construction and does not resolve the general Lovász conjecture.
