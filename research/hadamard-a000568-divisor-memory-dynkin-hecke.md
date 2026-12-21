# A000568: the divisor state and the level-11 path

The [archived exact Burnside program](../04-computation/a000568_exact_burnside.py) already counts by odd cycle type. The result here identifies the precise state for continuing a marked type, and gives a common operator with the [level-11 newform 11.2.a.a](https://www.lmfdb.org/ModularForm/GL2/Q/holomorphic/11/2/a/a/). The [earlier level-11 catalogue](../05-knowledge/results/two_hundred_switches_20261203/CATALOGUE.md) compared the good-prime Hecke law at 3 with the golden polynomial. The new comparison is between their actual path matrices, not merely the numbers 3 and 11.

## Read the fixed set from the divisor diagram

A permutational symmetry of a tournament has only odd cycles: halfway around any even cycle, a pair of opposite vertices swaps and its arc would reverse. For odd cycles of lengths r and t, edges between the cycles fall into gcd(r,t) orbits under the simultaneous rotation. A single cycle of length r has (r−1)/2 internal edge orbits (its unoriented cyclic distances). Thus all bits on these orbits may be chosen independently.

Let m_r be the cycle multiplicities and s_d = sum of m_r over multiples r of d. Put c = s_1. The number of free bits is

    E = (sum_d phi(d) s_d^2 - c)/2.

Proof: gcd(r,t) = sum_{d|r,t} phi(d). The diagonal terms in the quadratic expression before subtracting c are the cycle lengths, so halving after subtracting c gives precisely the internal counts and the unordered cross counts. Summing 2^E / product_r(r^{m_r} m_r!) over odd profiles of mass n gives A000568(n) by Burnside.

Append a marked r-cycle by incrementing precisely the divisors of r in the state. Its cost in new orbits is

    Delta_r = (r-1)/2 + sum_{d|r} phi(d) s_d.

This is also a genuine gluing operation: every invariant orientation on the old vertices has exactly 2^Delta_r extensions to the specified action on the enlarged set. The update orders commute in total, since the joint cross-term for r,t is gcd(r,t) either way. An exact recursion for labeled contributions is to reveal the cycle containing the smallest unused label. With u labels unused, the number of ways to make that cycle length r is (u−1)!/(u−r)!, after which u decreases by r and the orientation count is multiplied by 2^Delta_r. Start from an empty state and divide the total leaf weight by n!. This replaces tournament generation by reading odd-cycle seams. It does not eliminate the arithmetic needed to output A000568(n).

## Exact information required by this recursion

For a divisor-closed palette D, the smallest sufficient state up to observational equivalence is s restricted to D. Future layers cannot distinguish more: the added divisor marks are known. To prove the converse, observe all single-cycle increments for r in D. Subtract the internal contribution and apply Möbius inversion. This recovers phi(d)s_d for every d in D, hence the whole restricted s. (For a palette not divisor-closed, the minimal state instead consists of the observed linear combinations, one per allowed r.) If past lengths also lie in D, inversion recovers every m_r. Equivalently, the gcd matrix on D is Z diag(phi) Z^T, with Z the unit triangular divisibility matrix. In an unrestricted extension model at fixed mass n, the number of distinct states is therefore exactly the number of odd partitions of n. That is an information bound for individual marked states, not a complexity lower bound on computing the summed sequence by other means.

The first mass where cycle count and existing fixed-set size together do not suffice is 8. At types (1,7) and (3,5) both c=2 and E=4. An added 3-cycle introduces respectively 3 or 5 bits. The collision is absent up to 7 by enumerating the odd partitions there.

Even all prime-power counts together miss mixed divisors: compare 5,5,5,3,3,3,3,45 with 1,1,1,15,15,15,15,9. Both mass 72 and c=8, and both have s_3=5, s_5=4, s_9=1 (all other proper prime-power reads zero). But s_15 is respectively 1 and 4. Appending a 15-cycle therefore costs 49 versus 73 bits. The difference 24 is entirely on the mixed divisor, phi(15) × 3. Passing to prime chains alone is not reversible.

## Type A is literally the prime-power local diagram

In the gcd matrix, the prime-power chain 1,p,...,p^{k+1} has entries G_ij=p^{min(i,j)}. Normalize each vertex by p^{i/2}; the result R has entries rho^{|i-j|}, rho=1/sqrt(p). Its inverse is tridiagonal: multiply by (p−1) and the diagonal is p at the two endpoints and p+1 elsewhere, with adjacent off-diagonal entries −sqrt(p). Direct multiplication verifies this. Retain the k interior vertices (take the principal submatrix of the inverse, not the inverse of the principal submatrix). The result is

    B_k = (p+1) I - sqrt(p) Adj(A_k),

where A_k is the Dynkin path. For odd good p of the level-11 form, shift the diagonal by p+1−a_p. The resulting determinant is a_{p^k}: expansion at the last vertex gives D_0=1, D_1=a_p, D_k=a_p D_{k−1}−p D_{k−2}, the weight-two Hecke recurrence. At 3 the sequence is 1,−1,−2,5,1 through k=4, as the database gives. The input a_p is supplied by the newform, not computed by the tournament symmetry diagram. At 2 there is no even cycle in a fixed tournament. At 11 the level is bad and the good-prime recurrence is not the correct one.

This identifies a local operator, not an identification of A000568 with modular-form coefficients. For coprime palettes the gcd matrix factors as a tensor product, by the Chinese remainder theorem. Indeed if two permutations have disjoint prime supports, their Cartesian permutation has one length rt cycle for each pair of lengths r,t. Then 2E+c, the number of orbits on ordered vertex pairs including the diagonal, multiplies. The Burnside sum doesn't inherit that multiplicativity. This is the precise division between the local type-A rails and the mixed state needed to glue them.

## Small reproducible checks

```python
from math import gcd, factorial
from collections import Counter

def parts(n, low=1):
    if not n:
        yield ()
    for r in range(low, n+1, 2):
        for tail in parts(n-r, r):
            yield (r,)+tail

def cost(xs, r):
    return (r-1)//2 + sum(gcd(t,r) for t in xs)

def weight(xs):
    return sum(cost(xs[:i],r) for i,r in enumerate(xs))

def count(n):
    f = factorial(n)
    value = 0
    for xs in parts(n):
        z = 1
        for r,m in Counter(xs).items():
            z *= r**m*factorial(m)
        value += (f//z) * 2**weight(xs)
    assert value % f == 0
    return value//f

for n in range(1,8):
    k = [(len(xs),weight(xs)) for xs in parts(n)]
    assert len(set(k)) == len(k)
assert weight((1,7)) == weight((3,5)) == 4
assert [cost(xs,3) for xs in [(1,7),(3,5)]] == [3,5]
assert [cost(xs,15) for xs in [(5,5,5,3,3,3,3,45),
                              (1,1,1,15,15,15,15,9)]] == [49,73]
assert [count(n) for n in range(13)] == [
    1,1,1,2,4,12,56,456,6880,191536,9733056,903753248,154108311168
]
```
