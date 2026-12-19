# Three-error disjoint-pair repair with three small field checks

Continue [Euler's exact two-error bound](https://github.com/eliottcassidy2000/math/blob/8b2d9095c7dbac7d4164140fc8f1a5e67014bd2b/research/euler-disjoint-pair-sharp-two-error-marked-checksum.md) and [Shannon's erasure matroid](https://github.com/eliottcassidy2000/abstract-structures/blob/2926eb7b396c1168d01a9c81e907c4b4437df7ec/research/shannon-disjoint-pair-read-sharp-erasure-matroid.md). At n≡3 mod 4, n≥7, the original edge-report code is the even-size Eulerian subspace of the complete graph. Three ordinary edge reports may be wrong; the auxiliary bits are reliable.

**Bounds.** The auxiliary budget lies between ceil(log₂ binom(n,3)) and **3 ceil(log₂ n)**, so the general explicit construction is at most five bits above even the nonlinear lower bound. At n=7 the budget is between **6 and 7**, with an explicit seven-bit linear check below.

## The three checks

Label vertices distinctly in a binary field of degree m=ceil(log₂ n). Over the named edges of a report, send the three field sums whose edge contributions are
```
ab,       ab(a+b),       ab(a²+b²).
```
It suffices to check nonzero syndrome for every nonzero codeword of weight at most six, as that is the possible difference between two report reconstructions within three errors. Such an Eulerian even-size graph decomposes into a 4-cycle, a 6-cycle, or two edge-disjoint triangles. For a four-cycle the first checksum is the product of the two opposite-endpoint differences, which is nonzero.

For a triangle write e₁,e₂,e₃ for the elementary symmetric polynomials in its labels. The three checks are (e₂,V,e₁V), where V=e₁e₂+e₃=(a+b)(b+c)(c+a) is nonzero. The checks recover all three elementary symmetrics, hence the three named labels. In particular two different triangles cannot cancel all checks, whether or not they share a vertex.

For a 6-cycle separate the two alternating shores and index their labels a_i and b_i so that b_i meets the two a-labels other than a_i. Let P=sum a_i, u_i=P+a_i, and V=(a₁+a₂)(a₂+a₃)(a₃+a₁). If the first check vanishes, then sum u_i b_i=0. Its nullspace is exactly the span of the all-ones vector and (a₁,a₂,a₃), since those two independent vectors satisfy the equation. Thus b_i=s a_i+t and s≠0.

The second check now equals
```
sum_i u_i (b_i²+u_i b_i) = (s²+s)V.
```
Here sum u_i a_i²=sum u_i² a_i=V and sum u_i=sum u_i²=0. If it vanishes, s=1. In the third check substitute b_i=a_i+t in sum over i≠j of a_j b_i³+a_j³ b_i. The t=0 terms cancel in opposite orders, constant-row and quadratic-t terms vanish in characteristic two, and the term linear in t is t V. Since the two shores are disjoint, t≠0, so this last check does not vanish. This is the marked six-cycle test missing from the two-error read.

For the lower bound, fix a triangle T₀. For every triangle T the transmitted graph T₀+T is even Eulerian and can be received as T₀ after the three errors in T. Hence all binom(n,3) candidates need distinct auxiliary messages. For n≡3 mod 4 and m≥3, n≥2^(m−1)+3 and binom(n,3)>2^(3m−6), which gives the five-bit gap bound.

## Seven named vertices

Order the 21 edges lexicographically, starting bit numbering at zero. Send parity against these seven bitmasks:
```
931940, 1311509, 806686, 1535081, 1931908, 2050722, 575575
```
The following independent integer replay tests all 910 forbidden configurations:
```python
from itertools import combinations
edges=list(combinations(range(7),2))
bank=[931940,1311509,806686,1535081,1931908,2050722,575575]
seen=0
for k in (4,6):
    for I in combinations(range(21),k):
        v=0
        for i in I:
            a,b=edges[i]
            v^=(1<<a)|(1<<b)
        if v: continue
        seen+=1
        mask=sum(1<<i for i in I)
        assert any((x&mask).bit_count()%2 for x in bank)
assert seen==910
```
This is a 6-to-7-bit bracket, not a proof that seven is needed. All auxiliary reports here are assumed reliable.

The difference between the four-cycle factor, the three-label triangle certificate, and the last translated-six-cycle moment parallels the [opposite-pair cube seams](./tournament-parity-cube-equivariant-nonsplitting.md), the full [matching pooling collision classification](./matching-pooling-all-binary-collisions-and-extremal-fibers.md), and the [named-port atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md): the right extra read depends on the first configuration that survives the older checks.
