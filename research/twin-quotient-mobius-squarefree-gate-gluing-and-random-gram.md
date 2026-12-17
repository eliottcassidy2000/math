# Quotient-Möbius gates glue only across one valuation step

The [balanced full-octave Möbius reduction](https://github.com/eliottcassidy2000/abstract-structures/blob/ecc9e6797ffdec14b12ac8d7f6e66fd49225ff54/concepts/exact-vs-noisy-traces/twin-deficit-balanced-mobius-full-octave.md) keeps squarefree gates inside the quotients. Here is an exact gluing test for those gates and the resulting covariance in the [Pell-separated random model](https://github.com/eliottcassidy2000/abstract-structures/blob/91cd60e9e4880ab890e471ec6a12776ca5c38134/abstract-concepts/pell-squareclass-separation-and-random-named-root-chowla.md). It separates genuine multiplicity incompatibility from incompatible CRT roots.

A chart is an odd modulus q with a named root r of n(n+2)=0 mod q. Write u=gcd(q,r), v=gcd(q,r+2). At an odd start n the chart reports if n≡r mod q and both n/u and (n+2)/v are squarefree. For any finite bank of charts put L=lcm(q_i). First test CRT compatibility. If it holds, then each p|L is assigned to one common shore across all charts containing it. Let M_p and m_p be the maximum and minimum exponents v_p(q_i), with 0 included for charts not containing p.

* If M_p−m_p≥2 for any p|L, **no start can report in every chart**, even if the CRT roots are perfectly compatible.
* If all differences are at most 1, the simultaneous reporting density among integers is
       
      1/(2L) · ∏_(odd p∤L)(1−2/p²)
             · ∏_(p|L, M_p=m_p)(1−1/p²)
             · ∏_(p|L, M_p=m_p+1)(1−1/p).

In particular it is positive. The exponent of the selected shore is at least M_p by CRT; the strictest squarefree gate asks that it be at most m_p+1. Inside the common progression, the next two p-adic digits are uniform. If the extreme exponents differ by one, the first extra digit must be nonzero, explaining 1−1/p rather than 1−1/p². Outside L the two forbidden p² residues are 0 and −2; the restriction to odd n handles p=2 with no further gate. CRT proves the product for a finite wheel. Its tail tends to zero since for p>z not dividing the fixed L, the union bound for square divisors of either n or n+2 up to 2X is O(X/z+sqrt X). Thus the same product is the limit on each growing full octave.

For example the zero roots at q=3 and q'=27 are compatible as residue cards but never simultaneously report. The zero roots at 3 and 9 share exactly those starts in the common progression with v₃(n)=2, a proportion 2/3 before imposing other prime gates. Odd starts 9 and 27 respectively witness the report and its failure against the gate at 3.

## Pell-marked random covariance

Give primes independent fair signs f(p), and extend completely multiplicatively. Replace μ(a) by μ²(a) f(a) in each report. Keep the fixed sign mark f(q) on the chart before comparing charts. On its support the marked output is exactly f(n(n+2)), because q·(n/u)·((n+2)/v)=n(n+2). Its mean is zero since n(n+2) is not a square. The cited Pell separation makes the outputs at distinct starts within a single octave pairwise orthogonal. Therefore the covariance of the two marked full-octave sums, exactly for every X, is the number of simultaneously reporting starts. Under the fixed-chart limit, covariance divided by X is precisely the product above for any pair. For example the two compatible roots at 3 and 27 have covariance exactly zero for every octave, not merely asymptotically. No independence of the full sums is asserted, and removing the f(q) marks can change cross-modulus covariance.

This is the arithmetic version of the [same-residue, different-lift](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/residue-tree-precision/README.md) distinction: CRT sees the shared base point, but the admissible valuation band determines whether the two readings have a common lift. It is a control for the moving-Möbius problem, not a cancellation result for the actual Möbius signs.
