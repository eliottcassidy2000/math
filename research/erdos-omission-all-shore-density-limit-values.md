# All subsequential spread-three densities for growing rectangular shores

[Shannon's four-tetrahedron formula](https://github.com/eliottcassidy2000/math/blob/ba173053dfbb2c5dee36f8a84e7635d84c72284c/research/shannon-erdos-page-spread-all-rational-resonances.md) gives every fixed rational detuning by a Bernoulli sum. Evaluating its remaining resonances makes the complete limit set explicit, even for shore sizes with no convergent aspect ratio.

For coprime unequal h,k>0 and e=hc-kb fixed, the limiting fraction needing spread three is 1/2 plus the following correction:
```
e                   correction
0                   -1/(6 h k)
h-k                 -1/(12 h k)
h or -k             +1/(6 h k)
h+k                 -1/(12 k(h+k))
-h-k                -1/(12 h(h+k))
all other e           0
```
These cases are distinct apart from the grouping h or -k. For h=k=1 use [the near-square table](https://github.com/eliottcassidy2000/math/blob/d466e65aad2c41f9aed7ee21be1ea12e57495840/research/gauss-erdos-omission-fixed-shore-difference-four-densities.md): e=0 gives 1/4, |e|=1 gives 2/3, |e|=2 gives 11/24, and the rest give 1/2.

Here is the remaining algebra in the tetrahedron computation. Use the knot notation B=(h-k)/2, C=h-k, D=(h-k-e)/2, E=h-k-e from Shannon, with a=-k or h. The two weighted tetrahedron types (a,B,C,E) and (a,B,D,E) have multipliers 1/2 and 1/4 respectively. The exact ray e=0 and off-list cancellation are already evaluated there. At e=h-k only the second type doubles the integer knot 0; the contribution is (1/(24B))(1/h-1/k)=-1/(12hk). At e=h the doubled knot is E=a=-k in both types, with coefficients 2/[h(h+k)] and 4/[k(h+k)], respectively. At e=-k swap h,k and the sign of e. At e=h+k only the second type doubles D=a=-k with coefficient -2/[k(h+k)]; again reflect for the other sign. Each of these repeated knots is an integer and so has Bernoulli value 1/6. At possible coincidences with the nonphysical triangulation diagonal there is no extra repeated knot in these evaluations. Direct substitution of Shannon's formula checked the table for every 1<=k<h<=30 as well.

**Complete limit set.** Let b,c both go to infinity along any sequence and consider a subsequential limit of the spread-three frequencies. If some fixed nonzero pair (u,v) has uc+vb bounded along a further subsequence, choose a further constant value. Both coefficients must be nonzero with opposite signs, and division by their gcd gives a fixed rational detuning above. Otherwise every fixed relation escapes to infinity on the convergent subsequence, and [Euclid's generic phase theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/8ee89818bcc2fd12bc8b3f7912f08ffcade7a9b2/abstract-concepts/erdos-rectangular-page-spread-generic-half-density.md) gives 1/2. This dichotomy does not require an aspect-ratio limit or any bound on b/c. Conversely, all the displayed values occur: solve h v-k u=e integrally, and take (b,c)=(hn+u,kn+v); 1/2 also occurs generically.

Thus every unequal-rational resonance lies in [5/12,7/12], these two endpoints are sharp, and no growing rectangles have a limiting density strictly between 1/4 and 5/12 or strictly between 7/12 and 2/3. The only accumulation point of the set of limit values is 1/2. This classification is for the shared omission host and does not settle either unrestricted Erdős problem.
