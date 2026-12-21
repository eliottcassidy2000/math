# Erdős #25: exact Haar calibration for a rank-one guard dual

**Scope:** restricted guard-cost comparison, not a solution to Erdős #25. This gives a matching bound for the [crossing product example](https://github.com/eliottcassidy2000/math/blob/b76f9f6a90ab777343f9680b8aaae2cf5d6dfbb3/research/erdos25-crossing-product-guard-exponential-obstruction.md), for boards whose feasible guard dual factors across the core banks. An unrestricted dual need not have such a factorization.

## One marked tree: cumulative charge is dominated by an exponential with an atom at zero

On a probability space take a rooted laminar family with nonnegative charges a(C) on nodes. Assume the conditional subtree bound
```
sum_{D⊆C} μ(D) a(D) <= μ(C)
```
at every charged node C and at the root. Put Z(x)=Σ_{C containing x}a(C), and let c=E Z≤1. Then for t≥0 the call function H(t)=E[(Z−t)_+] satisfies H(t)≤c e^(−t).

Indeed, the event Z>t is partitioned by the first node C along a path where cumulative charge exceeds t. At that node the strict ancestor sum W is at most t, and all of C lies in the event. The conditional expectation of the excess on C is at most W−t+1≤1, by the subtree bound on the remaining charge, including the node. Consequently H(t)≤Pr(Z>t)=−H'(t) almost everywhere. Integrate the differential inequality from H(0)=c. The argument applies to countable congruence trees as well, since every cylinder has only finitely many strict containing divisor cylinders among the charged nodes, and a sum exceeding t has a finite crossing. The total charge is integrable by the root bound.

In particular Z can be replaced, for an upper estimate of each Laplace transform, by Y=BE, where B is Bernoulli(c) and E is an independent mean-one exponential:
```
E exp(−s Z) <= E exp(−s Y) = 1−c+c/(1+s),  s>=0.
```
Both means are c. For s>0, use the elementary identity e^(−sz)=1−sz+s²∫_0^∞(z−t)_+ e^(−st)dt; the call function of Y is exactly c e^(−t). The inequality controls all Laplace scales at once, not just a second moment.

## Tensor calibration

For d independent core banks with such charge arrays, write Z_j for their cumulative charges and c_j for their means. If the actual private reciprocal weight at each core rectangle is at least the product of its local charges, then the Haar hit mass μ satisfies
```
μ >= E[1−exp(−∏Z_j)] >= (∏c_j) u_d,
u_d := E[1−exp(−∏E_j)],  independent mean-one exponentials.
```
For the first inequality use the CRT product over independent private factors and bound each avoidance term 1−1/q by exp(−1/q). Summing the dominated rank-one charge at a core point gives the product of the Z_j. For the second inequality, condition on the other banks and apply the one-dimensional Laplace comparison with the product of their nonnegative intensities as s. Replace the banks in turn by independent B_j E_j. The result contributes zero unless all B_j are one, giving the displayed factor.

The product charges certify a divisor-bank lower bound of ∏c_j as in the crossing example: a guard using only core primes sees the product of descendant charge sums, and a guard containing a private prime can be charged only by its own row, up to the row's reciprocal modulus. If such a rank-one dual *attains* the actual minimum guard price, that price is at most μ/u_d. There is no claim that every minimum is exposed by a rank-one dual.

For normalized charge means c_j=1 the price is exactly 1, by the period-one guard. The finite trees with one missing child per node from the crossing example approach independent exponential charges with means 1, and their very small private factors' reciprocal probabilities can approximate the exponential avoidance. They make μ approach u_d, so the calibration μ/u_d is sharp in this class. For d=1 it recovers the constant 2, since u_1=1/2. For d=2 the calibrated price factor is 1/(1−E[(1+E_1)^−1]), strictly larger than 2. The geometric exit time is thus the extremal marked tensor, not merely an example witnessing a gap.

**Unresolved:** extend the first-crossing call argument to a genuinely nonseparable charge while retaining enough marks to price intersections, or produce a separating example at fixed dimension. The theorem does not supply the late integer exposure control needed for the unrestricted conjecture.
