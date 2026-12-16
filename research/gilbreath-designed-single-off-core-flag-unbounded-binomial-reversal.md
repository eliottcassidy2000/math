# One off-core positive flag can reverse the binomial bound on designed charts

[Littlewood's one-flag theorem](https://github.com/eliottcassidy2000/math/blob/9b0b02cc717515f6c344a8f11053f934aa791c4d/research/littlewood-gilbreath-one-off-core-flag-two-site-all-tail-bound.md) is for the literal leading cap-83 row. Its conclusion is not universal even for two retained sites controlled by distinct primes. A single excluded positive flag gives an **unbounded** factor above the matched-mean binomial in a family of literal CRT charts. For each chart the sign survives a whole clean tail.

## Two-column incidence

Let \(p\ge7\) be prime. Protect the endpoints at half-offsets 0 and \(5p\); the legal deleting residue at either prime excludes only residue zero. Take the outside site \(z=1\). For retained sites take:
* \(A=1+kp\), with \(1\le k\le4\) chosen so that \(A=0\bmod5\).
* \(B=\ell p\), with \(\ell\in\{1,2\}\) chosen so that \(B\bmod5\notin\{0,1\}\).

These are distinct interior half-offsets. Before conditioning, clearance of \(A\) depends only on the prime \(p\), and clearance of \(B\) only on prime 5, so the retained flags are independent. The excluded site clears when at least one deleting residue is 1. There are \(p+2\) equally likely pairs of legal residues satisfying this observation. Of them four clear \(A\), exactly one clears \(B\), and that one also clears \(A\). Thus the joint-clearance probability is \(1/(p+2)\). With the same average marginal, the matched binomial gives \(25/[4(p+2)^2]\). The ratio \(4(p+2)/25\) grows without bound through literal primes. At \(p=101\), the retained sites are \(405,202\) and the ratio is \(412/25\).

This does not contradict the [cycle minimality theorem](https://github.com/eliottcassidy2000/math/blob/4df66662736874b32d224f803f894ea2e7f2a72d/research/gilbreath-off-core-maximal-posterior-minimum-flags-and-cycle-rigidity.md): its two-extreme posterior with *equal* marginals is absent here. Here there are three posterior states, and the ratio becomes large because both marginals shrink.

## Persistence

Freeze that flag. The ratio of pair survival to the square of the average singleton survival starts at
\[
\rho_0=\frac{4(p-2)(p+2)}{(2p-1)^2}>1.
\]
At an additional prime \(q\) clean for the retained pair and the protected endpoints, put \(a_q=q-|E\bmod q|\ge q-2\). The pair survival is multiplied by \(1-2/a_q\) and each singleton survival by \(1-1/a_q\), so \(\rho\) is multiplied by \(1-1/(a_q-1)^2\). The excluded flag is not re-read.

For any subset of primes greater than \(5p\), the product of these factors is greater than \(1-1/(5p-3)\), by bounding the reciprocal-square losses by the sum over all integers and then integrating. This leaves \(\rho>1\): the numerator of the cross-multiplied inequality is \(16p^2-97p+67>0\) for \(p\ge7\). If \(p\ge13\), the same conclusion holds for any selection of clean primes greater than \(p\): the sum over odd integers bounds the loss by \(1/[2(p-3)]\), yielding the positive cross-multiplied numerator \(4p^2-58p+118\).

Since the sign of joint clearance minus squared average clearance equals the analogous survival sign, the reversal is permanent in these clean continuations. This uses the [conditional urn distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/d1cbf37cb8eb93aa9904b5ab2d243fc24076e962/abstract-concepts/gilbreath-cap83-conditional-urn-core-and-convex-order.md) between a named retained read and a read joining buckets outside the core; the [frozen-report tail rule](https://github.com/eliottcassidy2000/math/blob/492665aa62e7670a11557b009e04d1709a482e92/research/gilbreath-off-core-two-flag-minimal-census-and-permanence.md) propagates the sign after the observation.

### Exact residue-count replay

```python
from fractions import Fraction
for p in [7,11,13,17,101,103,997]:
    A=next(1+k*p for k in range(1,5) if not (1+k*p)%5)
    B=next(l*p for l in (1,2) if l*p%5 not in (0,1))
    C=[0]*4
    for x in range(1,p):
        for y in range(1,5):
            if x==1 or y==1:
                a=(x==A%p or y==A%5)
                b=(x==B%p or y==B%5)
                C[2*a+b]+=1
    assert C==[p-2,0,3,1]
    rho=Fraction(4*(p-2)*(p+2),(2*p-1)**2)
    assert rho*(1-Fraction(1,5*p-3))>1
    if p>=13:
        assert rho*(1-Fraction(1,2*(p-3)))>1
```
All examples are CRT charts designed from residue incidences, not data about consecutive-prime packets or the cap-83 one-flag bound.