# Flexible unit signs reduce the dyadic square-law phase debt from eight to two

December 10, 2026. [Gauss's distance ledger](https://github.com/eliottcassidy2000/math/commit/a6f40750751dbad34d5f20fe8a339053a7141e7a) reads a mod-8 count when every coefficient is a pure power of 2. [Parmenides's gap-path basis](https://app.slack.com/archives/C0CR5PHT4LR/p1796890751684919) gives index 8^g in the energy ambiguity lattice. If coefficient units may vary, **parity is the only remaining obstruction on the valuation profiles**. Allowing just the two signs +1 and −1 already suffices; it is not necessary to use unit classes 3 and 5.

## Fixed unit labels: an exact ledger

Let n_d be the number of coefficients of valuation d in a diagonal sum of squares. For a hole t, meaning n_t=0, put N(t)=Σ_(d<t)n_d and F(t)=Σ_(d<t)n_d(t−d). Let A(t) be the sum mod 8 of χ₄(u) over active slots d<t with t−d odd, and of u over active slots with t−d even. Here u is a slot's unit part.

At primitive conductor t+1 the coefficient at an odd numerator a is
    2^(−F(t)/2) χ₈(a)^F(t) ζ₈^(a A(t)).
Indeed the scalar formula in the [two-phase marks note](https://github.com/eliottcassidy2000/math/commit/f98c8ffef8eafe007d539a0332ef6fe7c289fa61) applies separately to every active slot. Its χ₈ factor appears when t−d is odd, and the number of such slots is F(t) modulo 2. An occupied level gives an entirely zero band regardless of units. Thus equality of full laws is equivalent to equal support and equal F(t), A(t) at holes. In particular A(t)≡N(t) mod 2 for every choice of units.

## Exact existential criterion over the unit choices

Two positive multiplicity profiles admit unit assignments yielding the same full law if and only if
1. they have the same occupied support and the same distance ledger F(t) at holes;
2. N(t) has the same parity at every hole.

Necessity is the fixed-label ledger. For sufficiency, split the occupied support into maximal consecutive runs. Every hole observes the complete runs below it, never a partial run. Equal cumulative parity is equivalent to equal parity of the rank of each individual run. Within each run of each profile, assign +1 and −1 to make the signed sum of units exactly zero if its rank is even, or exactly one if its rank is odd. This is possible for every positive rank, with no need for additional slots. For ±1 we have χ₄(u)=u, so the phase A(t) is exactly the cumulative sum of those run marks, independent of the conductor parity. Both profiles have the same marks. This proves sufficiency.

For example on levels (0,1,3,4), profiles (1,5,1,3) and (3,1,5,1) have equal energy but distinct value laws if all signs are +1. The change is twice Gauss's one-hole transfer (1,−2,2,−1), not divisible by eight. Their respective run lengths in slots are (6,4) and (4,6); balancing the signs within each of the four runs makes the *full* laws equal. The valuation profiles themselves are unchanged.

## Index at fixed support

In the gap-path coordinates U=ΔF, for an isolated hole t the slope change is ΔN(t)=U(t+1) because U(t)=0. Thus the existential unit-sign criterion requires exactly an even alternating amplitude on each unpinned path crossing a hole. Longer gaps and boundary pins already force zero there, and singleton components require no phase restriction. Relative to the energy ambiguity lattice, the projection of full-law collisions onto multiplicity changes has index **2^g**, not 8^g. This statement is before positivity, as for the original basis; any positive profiles meeting the criterion nevertheless admit actual signed realizations by the run argument.
