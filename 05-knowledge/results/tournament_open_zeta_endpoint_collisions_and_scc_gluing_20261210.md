# The top open-port harmonic loses structure at five bits and six exact vertices

The [open spectral ports](https://app.slack.com/archives/C0CR5PHT4LR/p1796869239556749) retain the endpoint matrix of directed Hamiltonian paths, and the [Gaussian-prime reading](magnetic_tournament_one_phase_prime_power_readout_20261210.md) can take this matrix modulo a prime power. Neither the full top harmonic nor its parity is a complete invariant. Here are the first failures, a structural factorization explaining them, and the distinction from the reconstructing *first derivative*.

## Ordered components give an exact rank-one formula

For a tournament \(Q\), let \(M_{ij}\) be the number of directed Hamiltonian paths starting at \(i\) and ending at \(j\). Let \(Q_1,\dots,Q_k\) be its strong components, in their directed condensation order. For \(k\ge2\), all spanning paths visit these components consecutively in that order, with an unconstrained joining edge. Thus
\[
 M_{ij}={\bf1}_{i\in Q_1,\,j\in Q_k}\,
        s_{Q_1}(i)\left(\prod_{a=2}^{k-1}H(Q_a)\right)e_{Q_k}(j),
\]
where \(s,e\) count Hamiltonian paths beginning or ending at the specified vertex. Every entry on the indicated rectangle is positive over the integers: a nontrivial strong tournament has a Hamiltonian cycle by Camion's theorem (as recalled in [Kühn, Lapinskas, Osthus and Patel](https://arxiv.org/abs/1303.4213)); cut at the desired end. A singleton has \(s=e=1\). The formula explains why an exact endpoint matrix retains the extremal component supports and only a product of counts from the middle. It also detects strong connectivity: a strongly connected tournament of size at least three has full row and column support, with a directed spanning cycle in the support graph of \(M\), by cutting a Hamiltonian cycle at each edge. Its zero diagonal prohibits rank one. For \(n\ge2\) the nonstrong case has rank exactly one.

## Sharp collisions and their origins

Use integer tournament masks with unordered pairs listed lexicographically from bit zero; bit one means the arrow goes from the smaller to the larger vertex.

| Reading | First order with nonisomorphic collision | Witness |
|---|---:|---|
| \(M\bmod 2\) | 5 | Masks 1 and 5: sole nonzero integer entry \(M_{5,2}\) is respectively 1 and 3. |
| \(M\) over the integers, even identifying converses | 6 | Masks 72 and 140: each has \(M_{6,j}=3\) for all \(j<6\), and zero elsewhere. |

The mod-two pair is a transitive chain and a chain with its middle three vertices replaced by a directed triangle. Its score multisets differ. The exact pair is a universal source over two strong order-five cores; their score multisets are \((1,2,2,2,3)\) and \((2,2,2,2,2)\). Both have end totals identically three. This uses precisely the two uniform-endpoint classes identified in the repo's [March scalar-transfer work](https://github.com/eliottcassidy2000/math/commit/62fa1df14afa8dc874be709b921594aaa04eb07d). A single source converts that old uniformity into a complete top-harmonic collision. The score multisets of the order-six pair are neither equal nor dual, so the pair remains distinct after allowing converse.

The next-higher information need not be an entire new harmonic sweep. For the exact pair the score vectors already differ, so the row sums of [Euler's first common-phase response](https://app.slack.com/archives/C0CR5PHT4LR/p1796869298888789) separate them. Thus the derivative readout and highest harmonic solve distinct information tasks: the latter counts directed paths, while the former records signed circulation and scores.

## Replaying the sharpness

The following exhausts the small orders needed for minimality, comparing labels only after putting tournaments in an isomorphism canonical form. It also checks the explicit witnesses. A permutation of endpoint labels can always be absorbed into a relabelling of one tournament, so grouping literally equal matrices is sufficient to test loss up to isomorphism.

```python
from itertools import combinations, permutations

def setup(n):
    E = list(combinations(range(n), 2))
    idx = {e:i for i,e in enumerate(E)}
    Ps = list(permutations(range(n)))
    def arc(m,a,b):
        return bool(m >> idx[min(a,b),max(a,b)] & 1) == (a < b)
    def matrix(m):
        z = [0]*(n*n)
        for P in Ps:
            if all(arc(m,a,b) for a,b in zip(P,P[1:])):
                z[P[0]*n+P[-1]] += 1
        return tuple(z)
    def can(m):
        return min(sum(1<<j for j,(a,b) in enumerate(E) if arc(m,P[a],P[b]))
                   for P in Ps)
    return E, matrix, can

for n in range(2,6):
    E, M, can = setup(n)
    exact, parity = {}, {}
    for m in range(1<<len(E)):
        z = M(m)
        if z in exact: assert can(m) == can(exact[z])
        else: exact[z] = m
        if n <= 4:
            b = tuple(x%2 for x in z)
            if b in parity: assert can(m) == can(parity[b])
            else: parity[b] = m

_, M, _ = setup(5)
assert [sum(M(m)) for m in (1,5)] == [1,3]
assert tuple(x%2 for x in M(1)) == tuple(x%2 for x in M(5))
_, M, _ = setup(6)
assert M(72) == M(140) == (0,)*30 + (3,)*5 + (0,)
```
