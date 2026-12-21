# Biased slab refresh: exact slow-mode crossover

Start with the [balanced matching atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/balanced-matching-refresh-and-lucas-parity.md) and the [fair spectrum](./euclid-balanced-slab-matching-exact-spectrum.md). For each cross-shore matched pair independently, retain the endpoint in X with probability (1+q)/2, where -1<=q<=1. The walk is still self-adjoint and fixes the uniform m-of-2m slice. Its exact largest nonconstant absolute eigenvalue for m>=2 is
```
max(|q|, q^2+(1-q^2)/(2m)).
```
Thus the slowest layer is quadratic below |q|=1/(2m-1), and linear above that threshold (ties at the threshold and endpoints). Negative q gives an alternating linear mode. On the opposition quotient, where only even layers survive, quadratic is slowest throughout.

## Formula
Put u=q^2, use falling factorials, and let a_s=binom(2s,s)s!/[4^s (m)_s] be the fair even eigenvalue from the previous note. On Johnson degree j the eigenvalue is
```
sum_{s=0}^{floor(j/2)} binom(j,2s) a_s q^(j-2s) (1-u)^s.
```
Evaluate the product of j coordinate contrasts at an input where all j contrasts equal +1. In centered signs, each of the 2^j monomials chooses a name from each contrast; its expansion sign cancels the signs attached to its selected shores. If it selects both endpoints of e actual matching edges, its corrected expectation is q^(j-2e) rather than q^j. Expand each such edge's factor 1 as q^2+(1-u), then count ways to distinguish s actual edges. Pick their 2s contrast slots, choose s of those slots to supply the first shore (and the others the second), and match them in s! ways with probability 1/(m)_s. Their prescribed endpoint choices contribute 4^(-s). This yields the stated formula, including q=0 by the polynomial identity.

## Sharp comparison at every layer
Write the even degree 2k expression in Bernstein basis binom(k,s)u^(k-s)(1-u)^s. Its coefficients are b_s=(k-1/2)_s/(m)_s. For odd degree 2k+1, remove one factor q; the corresponding coefficients are (k+1/2)_s/(m)_s. The odd coefficients are in [0,1], so all odd layers have magnitude at most |q|, attained by degree 1. For even 2k, the linear function u+(1-u)/(2m) has coefficients 1-(s/k)(1-1/(2m)) after elevation to the same Bernstein degree. They dominate b_s: at s=0 equality; for 1<=s<k use b_s<=2^(-s)<=(k-s)/k; at s=k use that the fair eigenvalues decrease with even degree. Thus degree 2 dominates every nonconstant even layer. Solving equality between the two leading magnitudes gives the crossover.

The singular-value statement gives the maximum retained normalized correlation of any centered real observables after the biased refresh, including centered Lucas-mask parity tests. It applies only to this named artificial lane, not to the actual prime-gap distribution. At fixed distance instead of independent biased selection, the conditional operators are the distance kernels of the Johnson scheme; compare [Amireddy et al., multislice walks](https://drops.dagstuhl.de/storage/00lipics/lipics-vol353-approx-random2025/html/LIPIcs.APPROX-RANDOM.2025.34/LIPIcs.APPROX-RANDOM.2025.34.html). Mixing these distance kernels with the binomial law is what yields the elementary coefficients above.

Replay: for m=2,..,8 at p=(1+q)/2 in {0,.1,.44,.5,.77,1}, evaluate all 210 nonconstant layer values directly from the sum over Y, weighting each Y by p^t(1-p)^(m-t)/binom(m,t) with t=|X intersect Y|. All agree with the formula and the norm bound.
