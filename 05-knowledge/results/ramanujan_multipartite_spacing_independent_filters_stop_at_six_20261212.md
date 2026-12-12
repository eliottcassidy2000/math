# Fixed-radius, equally spaced moment filters stop at six pairs

There are six-pair integer profiles with radii independent of center spacing that match all moments through degree six for every sufficiently large spacing ([Euler](https://github.com/eliottcassidy2000/math/commit/874418aff97c713ba2cd33f1d95db4391fbfadf9), [Fermat's gap and sign calculation](https://github.com/eliottcassidy2000/math/blob/5a1355d99aa4c5889f147769ee21e26c28e16deb/05-knowledge/results/fermat_multipartite_pair_cut_sign_bound_and_six_pair_p6_20261212.md)). The mechanism stops *exactly* there, even if the fixed radii at later degrees may be arbitrary reals and need not follow a binomial filter by assumption.

**Theorem.** For m≥7, consider m pairs at centers hi, i=0,…,m−1, with two fixed lists of nonnegative radii. Unless the radii lists coincide, the paired profiles cannot agree through moment m at floor(m/2) distinct positive spacings h. With binomial squared-radius differences given in advance, at most floor((m−4)/2) positive spacings can work. In particular a seven-pair binomial filter can match through p₇ at at most one positive spacing, over the reals.

A global equal translation, even one depending on h, changes none of these conclusions because each comparison matches all lower moments too. No separation assumption is needed for the obstruction. This does not rule out one tuned gap, unequal gaps, or radii that change with spacing. The ideal Prouhet–Tarry–Escott constructions in [Borwein–Lisoněk–Percival](https://www.cecm.sfu.ca/~pborwein/PAPERS/P163.pdf) vary the profiles themselves. [The ideal-pair seam constructions](https://github.com/eliottcassidy2000/math/commit/284f14269cc9069b84539584e758f409880e2cb6) likewise do not impose a fixed-radius scaling law.

## Three coefficient strips

Write n=m−1, Uᵢ=Rᵢ², Vᵢ=Sᵢ². The centered power-sum difference at degree k is
~~~text
2 Σ_{j≥1} binom(k,2j) h^(k−2j) Σ_i i^(k−2j) (Uᵢ^j−Vᵢ^j).
~~~
After removing h^(k mod 2), this is a polynomial in h² of degree at most floor((k−2)/2). Thus floor(m/2) positive gaps imply the vanishing of every coefficient for every k≤m. If the differences in squared radii already have alternating binomial form, the j=1 strip vanishes automatically, and degree drops by at least one, giving the sharper spacing bound by the same argument.

Let zᵢ=(−1)^i binom(n,i). The first coefficient strip says dᵢ=Uᵢ−Vᵢ is orthogonal to all powers i^t for 0≤t≤n−1. By Vandermonde it is a scalar multiple gz of the binomial row, with g≠0 for a nontrivial comparison.

Use a simple interpolation observation: if Fᵢ is orthogonal against zᵢ i^t for 0≤t≤b, its degree-n interpolant has degree at most n−b−1. Indeed ∑zᵢ i^j vanishes for j<n and is (−1)^n n! at j=n; applying the equations in order eliminates the top coefficients one at a time. This is the same annihilator mechanism as in the archive's [sharp binomial diagonal hierarchy](https://github.com/eliottcassidy2000/math/blob/4806a6f12a490f8575dbd50cd0ef4d3645ea91bb/01-canon/theorems/THM-4364-sharp-binomial-diagonal-annihilator-hierarchy.md), here applied to *three different powers of squared radii*.

The j=2 strip gives ∑ zᵢ i^t Lᵢ=0 for t≤m−4=n−3, with Lᵢ=Uᵢ+Vᵢ. It follows that Lᵢ is sampled from a **quadratic** L. The j=3 strip gives ∑ zᵢ i^t(3Lᵢ²+g²zᵢ²)=0 through t≤m−6=n−5, since Uᵢ²+UᵢVᵢ+Vᵢ²=(3Lᵢ²+dᵢ²)/4. This forces 3Lᵢ²+g²zᵢ² to be sampled from a quartic, so zᵢ² itself must be sampled from a quartic.

That is impossible for every n≥6. If P of degree d≤4 interpolates the squares binom(n,i)², the neighboring-binomial ratio makes
~~~text
(X+1)² P(X+1) − (n−X)² P(X)
~~~
vanish at X=0,…,n−1. Its degree is d+1≤5 and its coefficient there is (d+2+2n) times the nonzero leading coefficient of P. This contradiction proves the theorem.

## Why the seventh read matters over the reals

At exactly seven pairs, the sixth read alone does not give the real obstruction. Let x range over −3,…,3, let z=(1,−6,15,−20,15,−6,1), and use these two squared-radius lists:
~~~text
Uₓ=(200+√7 x³+3zₓ)/2,     Vₓ=(200+√7 x³−3zₓ)/2.
~~~
They are positive, each radius is below 13, and at centers hx the pairs are disjoint for h≥26 (a common shift can make every part positive). Here L is genuinely cubic. Up through degree six the j=2 equations only see t≤2, so L passes them. The j=3 condition only sees t=0: the unsigned leading contribution from 3L² is 3·7·720, and that from 9z² is 9·(−1680), exactly canceling. At degree seven the j=2 t=3 read detects the cubic immediately. Direct integer arithmetic in Q(√7), clearing powers of 2, gives the exact centered gap
~~~text
p₇(U) − p₇(V) = 151200 √7 h³.
~~~
Here p₇ denotes the powers of the actual parts hx±√Uₓ and hx±√Vₓ. This isolates what the seventh read adds to the rational seven-pair obstruction from the sixth read; it is not an integer seven-pair witness.
