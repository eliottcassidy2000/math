# Erdős 50: slope tests in the Gilbreath limit and the totient product

The [pinned Erdős 50 challenge](https://conjectures.io/problems/erdos50-erdos-50) asks whether the limiting CDF of φ(n)/n can have a finite positive derivative at any point of [0,1], including derivatives relative to the interval at its endpoints. Almost-everywhere singularity does not decide that question. The [cap-three Gilbreath limit](gilbreath-cap-three-nondyadic-singular-scaling-law.md) supplies an exactly soluble comparison.

## A two-interval tilt rules out every positive derivative in the gate model

Let μ be the limiting address law. For a binary prefix w of length m, define A(w)=Σ_{zero digits of w}2^(number of ones strictly to their right). Then its dyadic cylinder has mass (A(w)+1)/3^m. To see this, add the contributions of each possible forced-zero digit within w and the probability 3^(−m) of that prefix when the forced digit is still in the future. In particular its left and right children have weights proportional to A(w)+2 and 2A(w)+1.

If a distribution has a finite positive derivative at x, both children of the length-2^(−m) dyadic interval containing x must have mass asymptotic to the derivative times 2^(−m−1): all endpoints are within 2^(−m) of x, so differences of the differentiability estimates give the assertion even when x lies very close to an endpoint. In the gate model, for x<1 choose a binary expansion with infinitely many zeros (the terminating one at dyadic points). Then A(w) grows without bound and the two child masses have ratio tending to 1:2, a contradiction. At x=1 the cylinder 11…1 has mass exactly 3^(−m), so the left derivative is zero by comparison at consecutive dyadic scales. Thus the gate law has no finite positive derivative anywhere. This result is stronger than singularity but is not a proof for the totient law.

## A finite prime-core test for the actual totient target

Use the independent-divisibility realization of the Schoenberg law in logarithmic coordinates:
```
X = −log(φ-ratio) = Σ_p B_p log(p/(p−1)),   P(B_p=1)=1/p.
```
Finite independence follows from CRT. For actual integers sampled uniformly through N, the expected log-tail over p>Y is at most Σ_(p>Y) log(p/(p−1))/p, uniformly in N, since floor(N/p)/N≤1/p. The same bound under the product model tends to zero, so finite truncations converge to the same law. No model of consecutive primes is used.

Write X_Y for the finite core and T_Y=X−X_Y. For integer Y≥2, 0≤E(T_Y)≤2/Y by comparison with Σ_(n>Y)2/n². For r>0 put Y=ceil(4/r). Markov and independence therefore give the explicitly checkable inequality
```
P(X∈[x−r,x+2r]) ≥ (1/2) P(X_Y∈[x−r,x+r]).
```
A necessary condition for a finite derivative of the CDF at x is that the finite-core mass on the right be O(r). That mass is a sum over prime selections S⊆{p≤Y}, each with center Σ_(p∈S)log(p/(p−1)) and weight ∏_(p≤Y)(1−1/p) / ∏_(p∈S)(p−1). Thus *one* sequence of nearby core atoms with weight/r unbounded rules out a finite derivative, as does unbounded pooled weight/r from many smaller atoms. The logarithmic change of variable preserves finite positive derivatives at any nonzero φ-ratio, including the one-sided derivative at ratio 1. This core test does not cover ratio 0 and does not establish that such sequences exist at all putative positive-slope points. The arithmetic challenge is to bound, or contrast, those weighted moving-window masses without freezing the prime cutoff.
