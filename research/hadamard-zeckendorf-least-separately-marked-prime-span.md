# The least spacing for equal carry transcripts on separately marked roots

Extend the [two-root prime-switch census](https://github.com/eliottcassidy2000/abstract-structures/blob/2c41a85a36605e29c1e96557ea6f7897794832e6/concepts/local-update-global-read/shared-actual-prime-switch-carry-chamber-census.md) and the [fourth-power growing-sieve bound](hadamard-zeckendorf-exact-carry-mesh-and-rule90-transport.md). These are the exact geometric and small-prime-wheel requirements, not a theorem that the resulting tuples are prime.

At depth K≥1 the largest linear chamber has width exactly w=2^(-K). The finest partition has that spacing; on the circle it has 2^K cells and at most 2^K−2 of them can be hit by the total of the older marks. Thus at least two finest cells are uncut, and at most one can straddle the endpoints of the linear phase window.

## Arithmetic-progression roots

Allow L≥2 roots at u,u+s,...,u+(L−1)s, each reading its own depth-K transcript. A common transcript occurs for a nonempty open phase interval iff

```
(L−1) ||sα|| < 2^(-K).
```

In fact if the phases all lie in one open chamber of width w≤1/2, consecutive differences of their lifts have magnitude <1/2 and are congruent to sα modulo one. They are all the same signed representative so the span is exactly (L−1)||sα||. Conversely the translated progression in a widest chamber fits precisely under this inequality. Irrational rotation realizes every phase interval, even with u in any prescribed fixed ordinary residue class. More generally for arbitrary offsets, their smallest enclosing circular arc gives the same test, but one needs the whole arc, not just pairwise phases.

Let P_L be the product of all primes ≤L. If the L roots are all prime and above L then P_L|s: if a small prime does not divide s, the L positions visit zero modulo that prime. Conversely no prime outside P_L covers *all* starting residues since at most L residues are forbidden, so this condition on s is exactly the usual local admissibility condition for the L translated forms. Including any fixed finite wheel does not change the phase test, since we can fix a surviving start class and use rotation as above.

Let β=||P_L α|| and let q be the first convergent denominator of β with ||qβ||<2^(-K)/(L−1). Then the least locally admissible spacing is P_L q. This is the standard best approximation of the second kind (here β is in (0,1/2), so the first denominator 1 uses numerator zero). This explicit minimum replaces the crude lower bound from the quadratic norm. It is not a simultaneous prime-existence assertion.

For two odd roots β=||2α||=√5−2=[0;4,4,4,...]. Its denominator recurrence q_(j+1)=4q_j+q_(j−1) gives 2q_j=F_(3j+3), and the return error is α^(3j+3). Thus the exact least even spacing is the first of 2,8,34,144,... with α^index < 2^(-K).

## Finite echoes

In each row the entries are the least common step for depths K=1,...,8, in the carry phase model with the required L-prime wheel.
```
L   P_L  least steps
2  2  2  2  8  8  34  34  144  144
3  6  18  18  42  144  144  144  144  1974
4  6  18  42  102  144  144  144  1830  1974
5  30  60  330  720  720  1830  1830  13530  13530
6  30  60  330  720  1830  1830  1830  13530  13530
```
In particular three roots at depth four already need step 144 and span 288: those two marks come from the *same root condition*, rather than an identification with an earlier source using the same numbers. The next arithmetic task is to realize or exclude such marked spacing on actual consecutive-prime patterns with their native roots, not the common enclosing start.
