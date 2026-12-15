# Root gates: residue-field savings versus a fixed cross-prime denominator

The [finite geometric rational frontier](https://github.com/eliottcassidy2000/math/blob/6a9cce9ce0a029bdbf26372333a9ef4185364514/research/nemenyi_roth_geometric_root_gate_exact_rational_degree_frontier_20261215.md) chooses its denominator in F_p[t]. A denominator fixed in Q[t] before p is a different resource: **only monomials can be units at every unit slope for all sufficiently large good primes**. Consequently the deepest numerator saving at an individual prime generally does not survive a fixed denominator. For the geometric form there is an exact parity distinction, not just a degree bound.

## Finite problem for arbitrary roots and weights

Work over F_p, let N=p−1, and let C be the function on F_p^× supported on r distinct roots S, with nonzero weights w(a). Put G=Π_(a∈S)(t−a) and W=(t^N−1)/G. A torus-unit denominator Q forces P=W A. Since W(a)=−1/(a G′(a)), the gate equation is
```
A ≡ −t G′ w Q (mod G),
```
where w is interpreted by interpolation on S. Thus minimum possible numerator degree is N−r, reached precisely when A is constant nonzero. Define Q₀ as the unique polynomial of degree <r with Q₀(a)=−1/[a G′(a)w(a)]. The least degree of a torus-unit denominator attaining N−r is exactly deg Q₀ if Q₀ has no unit zero, and r otherwise. Below degree r the congruence leaves only scalar multiples of Q₀. At degree r, Q₀+cG is nonzero on the roots; each other unit forbids at most one c and there are fewer than p of them. This gives a general fixed-field test without solving a full numerator/denominator system.

## Fixed denominators across primes

For Q∈Q[t] nonzero, factor off t^e and clear denominators. If the remaining polynomial q(t) is nonconstant with q(0)=c≠0, q(cn)/c is an integer polynomial with constant term 1. Taking n through multiples of any finite product of primes yields values coprime to that product and sometimes larger than one in absolute value. Thus q has infinitely many distinct prime divisors across its values, and after omitting primes dividing c and denominators those give actual unit zeros modulo infinitely many primes. No finite bad-prime list fixes this. Conversely any nonzero scalar times t^e is a unit at all unit slopes for all sufficiently large primes.

Consequently a fixed denominator just shifts the Fourier indices. For Q=t^e, the exact highest numerator degree is N−j₀(e), where j₀(e) is the first j∈{1,…,r} with Σ_(a∈S) w(a) a^(j+e) nonzero. Vandermonde guarantees that such j exists. This is the shifted version of the [root-gate moment criterion](https://github.com/eliottcassidy2000/math/blob/1b28317988a537dc4b5297d8154ce06c6c5c15e1/research/roth_fixed_axis_root_gate_exact_fourier_degree_binomial_extremizer_20261215.md). The numerator may still be chosen after p; only its denominator is fixed in the comparison. Nor does the assertion rule out a polynomial denominator designed just for one selected latitude or a restricted externally filtered set of primes.

## Geometric case: at most one degree survives, and only at odd root order

For f=1+t+⋯+t^(m−1), write g=gcd(m,p−1). When g>1 the unit roots are μ_g minus 1 and w(a)=m/(a−1). Put S_n=Σ_(a∈μ_g,a≠1) a^n/(a−1). Involution a↔a⁻¹ yields S₀=−(g−1)/2. The exact recurrence S_(n+1)−S_n=g·1_(g|n)−1 then gives S_n=(g+1)/2−n for n represented by 1,…,g. Since p is larger than the fixed geometric degree, the only zero is n=(g+1)/2 when g is odd; for even g none vanish.

It follows that:
- For even g the least numerator degree is always p−2, regardless of the fixed monomial.
- For odd g≥3 it is p−3 precisely when 2e+1≡0 mod g, and p−2 otherwise. No fixed denominator yields a larger drop.
- If m is odd, one denominator t^((m−1)/2) achieves the one-degree drop simultaneously for every nontrivial g at all good primes. If m is even then every g for odd p is even, and no drop survives.

For example f=1+t+⋯+t⁴ at p=31 has the residue-field numerator degree 26 with a tailored denominator. A cross-prime torus-unit denominator can lower p−2=29 only to 28, achieved by t². The polynomial portion of the whole derivative does not affect these top degrees for sufficiently large p at fixed m,e. A finite replay checked the moment formula for 2,302 prime/divisor/exponent triples. None of these whole-torus costs is the cost of the actual marked nonroot source read.

Archive dictionary: [root-gate Fourier atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/09f78024feb860c4532b4a2072b5941c3a153a4b/abstract-concepts/root-gate-fourier-moments-and-binomial-rigidity.md), [fixed-form leading shell versus allowed variations](https://github.com/eliottcassidy2000/abstract-structures/blob/5cca1a5ab149a7235d838e3cca636e40153fe3ca/abstract-concepts/filtered-witt-value-lift-and-projective-shell.md), [marked staircase](https://github.com/eliottcassidy2000/translations/commit/c88b31a98d24f18a5fdb5234680259f8a0c1acf6), [Witt tests](https://github.com/eliottcassidy2000/each-problem/commit/594adfc908b68424e69cac5e9e20a6d0b802b8fc), and [fifth-shell number index](https://github.com/eliottcassidy2000/numerology/commit/433e4e12e98453a8c28b3aab908d163767b4bc45) (coincidence only). This does not identify a common higher Witt lattice.
