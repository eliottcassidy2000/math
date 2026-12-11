# At multiplier two a multifactor spectrum cannot realize the full binary cube

[Lagrange's flat CRT filters](https://github.com/eliottcassidy2000/math/commit/213b360fdc3623aba0e9e29dd5a88e590c7b8325) realize a full cube of all factorwise sign choices in the all-plus full-spectrum observer when the binary multiplier is large, and even at multiplier two for prime powers. At multiplier two the multifactor case is genuinely different:

**For N=n+1=2m with m odd and at least two distinct prime divisors, no all-plus spectrum fiber contains the full 2^τ(m) binary sign words. In fact it contains at most (3/4)·2^τ(m). More generally the fraction of the full cube is O(1/√ω(m)), where ω counts distinct prime divisors.**

This is a bound on fiber size, not the exact adaptive guard depth. A subset of a cube may still require as many physical coordinate reads as the whole cube.

## CRT supports cannot all be disjoint

Use the established all-plus observer readout (trace, norm) in R=Q[z]/(z^(2m)+1), with star z↦z^(-1). Fix a trace/norm record. On every factor, the antistar part is fixed up to a single sign, since its square is fixed in that field; it may also be zero. In physical coordinates every algebraic candidate is

    E + Σ_(a|m) ε_a B_a,

where E is fixed by star and B_a is supported spectrally on the single factor indexed by order a. Call a factor active if B_a≠0. Overlaps in **physical** supports are allowed algebraically, but they restrict which sign choices give coordinate values ±1.

Put y=−z²; then y^m=1 and write an element uniquely as U(y)+zV(y). On the order-one factor the antistar direction is necessarily a nonzero multiple of

    z(1+y+...+y^(m−1))

if that factor is active. For example its even part is star-fixed, and the relation y=1 turns z^(-1) into −z. Its physical support contains every odd coordinate, with alternating coefficients in the z-word.

On a factor of prime order p dividing m, each of U,V satisfies (y^p−1)U=(y^p−1)V=0. Hence each nonempty part contains a whole exponent class mod p in its own parity rail. For two different primes p,q the classes in the same rail necessarily intersect by CRT. The same reasoning gives simultaneous intersection for any chosen nonempty parts for distinct primes that use one rail.

If every algebraic factor is active, and some elementary prime direction uses the odd rail, it overlaps the order-one direction. Otherwise at least two elementary prime directions use the even rail and overlap there. If any factor is inactive, the fiber has at most half the full cube to begin with.

## Convert a physical overlap into an entropy loss

At a physical coordinate where s active directions overlap, fix all other signs. The remaining allowed assignments have a nonzero weighted sum equal to one of two prescribed values, because the physical bit must be ±1. After absorbing coefficient signs, this is a union of two antichains in the s-cube: along a strict subset inclusion the sum strictly increases. A random maximal chain meets those two levels at most twice. Thus the family size is at most the sum of the two largest binomial coefficients (the maximal-chain LYM inequality), in particular fraction O(1/√s), and at s=2 at most 3/4. The overlap found above gives the main finite bound.

For the more general estimate, let u be the number of active elementary prime factors. Choose a nonempty rail for each. At least ceil(u/2) use the same rail, whose support classes have a common site by CRT. At most a fraction O(1/√u) of active sign assignments can survive. If u<ω(m)/2, inactivity itself costs a factor at most 2^(−ω(m)/2). Together these give the claimed O(1/√ω(m)). With an active order-one direction, an odd-rail overlap carries one further sign.

This pinpoints the small-width obstruction without assuming cyclotomic quotients are flat. Compare the marked tournament distinction between a full response fiber and a linear collection of directions: a direct product in the coefficient field need not be a cube of physical bit flips.
