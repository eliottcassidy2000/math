# Four exact masks on arc-transitive wings, and when complementary pairs fail

This complements [the universal 56/36 banks](hadamard_shortest_fair_apex_banks_fibonacci_wings_20261212.md) and [Hardy's fixed transitive four-mask result](https://github.com/eliottcassidy2000/math/commit/87d732d03afc5b52367cf287aabf6ee0e233426e). Suppose the core is an arc-transitive tournament, or more generally that its apex cut weights are constant w and its charges are zero. For arc-transitive tournaments these hypotheses follow from invariance on unordered pairs and vertices. In the nontrivial case n is odd and at least three. A mask of size k then has exact count H+w k(n−k).

**Four masks always suffice in this class.** But **two complementary pairs** suffice if and only if n is a sum of two squares. In particular Paley(7) admits an exact four-mask bank but no exact bank made of two complementary pairs. This distinguishes balancing the mean from balancing the physical repair involution.

## Four masks

Equality with the fair mean is

    Σ_(i=1)^4 k_i(n−k_i)=n(n−1),

or equivalently Σ_(i=1)^4 (n−2k_i)^2=4n. By Gauss's theorem that every nonnegative integer is a sum of three triangular numbers, write (n−1)/2 as a sum of three triangulars and a fourth zero triangular. Using 8T_x+1=(2x+1)^2 gives four odd squares totaling 4n. For n≥5 each odd square root is ≤n; n=3 is immediate (3,1,1,1). Choose its sign to give an integral k_i between 0 and n. Four distinct masks can be chosen: when several sizes coincide take different subsets (any internal size has at least n choices, and the symmetric size n−k also works). For n=3 the sizes can be 0,1,1,1.

The standard lower bound of four applies even allowing repetitions. Every count is odd. Meanwhile the fair mean is H plus one fourth of the ordered nonempty two-path cover count D. The slot identity gives D=F_T(2)−2H≡2 mod 4 for n≥2: the empty cycle packing contributes 2^n and every nonempty packing at x=2 contributes a multiple of four. Thus the mean is an odd half-integer; an average of B odd integers can equal it only if 4|B.

## Restricting to complementary pairs

A complementary pair uses k and n−k, which have equal count. Hence the required equation is

    (n−2k)^2+(n−2l)^2=2n.

Any integer solution at odd n has both coordinates odd and absolute values ≤n for n≥3, so it gives physical masks. The equation is equivalent to representing n by two squares: map (a,b) to ((a+b)/2,(a−b)/2) and invert. For Paley(7), 7 is not a sum of two squares, but the size bank 1,3,3,3 gives cut sizes 6+12+12+12=42, exactly the required sum. This is an explicit zero-bias obstruction to a symmetric budget, even on a highly symmetric core.

The same calculation works whenever w is constant and the charge vanishes, irrespective of how that state arose. This solves the fixed four-mask question on the arc-transitive family, not on arbitrary named wings.
