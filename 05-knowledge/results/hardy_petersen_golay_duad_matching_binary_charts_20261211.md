# Two binary incidence charts inside the Petersen–Golay lift

This continues [Euler's 6×10 norm array and ternary Golay lift](https://app.slack.com/archives/C0CR5PHT4LR/p1796948160193899), and reconnects to the repository's [earlier signed Mathieu hexad session](https://github.com/eliottcassidy2000/math/commit/e567dd2dde60cb686e2144e106343c4e12ce8fff). The classical Golay/Witt correspondence is not the claim. The point is to identify the two signed families in the actual local-norm coordinates, and exactly what their binary product hides.

Let the ten points be the unordered 3+3 splits of six axes. Orient each split as in Euler's array; write σᵢ(x)=±1 for the sign of axis i at x. Let C₅ be the ternary span of the six rows (σᵢ,1,1); C₊ and C₋ are its two self-dual Golay extensions, exchanged by swapping the last two positions. For either sheet the hexads through both appended positions have exactly these forms after removing the appended pair:

* For each of the 15 axis duads d={i,j}, a tetrad D_d of the splits keeping i,j together. Its two appended values are equal, since (σᵢ+σⱼ,−1,−1) is its representative in C₅.
* For each of the 15 perfect matchings M of the six axes, a tetrad S_M of the splits cutting every edge of M. Its two appended values are opposite. To see it, pick one endpoint of each edge and let w_M be the product of those three signs on splitting partitions, zero elsewhere. Dotting w_M with any axis row sums a nonconstant degree-two monomial in the three independent signs over the eight oriented splitting choices; the summand is unchanged by global complement, so the sum over four unordered splits is zero. Thus (w_M,1,−1) and (w_M,−1,1) belong to C₅⊥, have norm zero, and pair to 4−2=2 mod 3. They give the two distinct isotropic lines of C₅⊥/C₅, one in each sheet. Picking other endpoints may only swap the sign convention.

For distinct duads, the corresponding tetrads intersect in 1 point if the duads overlap and 2 otherwise. For distinct matchings, the tetrads intersect in 2 points if the matchings share an edge and 1 otherwise: their union is a 4-cycle plus a common edge, or one 6-cycle, respectively, and we count simultaneous 2-colorings up to reversal. Cross-intersection is 0 when d∈M and 2 otherwise (the two d-endpoints then lie on distinct matching edges and requiring equal colors is one constraint). All 30 tetrads are distinct, and their 30·4 triples exhaust the 120 triples without repetition. This proves the derived Steiner system S(3,4,10) directly, with no design-classification appeal. It also proves there are no other hexads through the pair: two distinct supports in a ternary code of minimum distance six cannot share five points, since one of their signed sum and difference would then have weight at most four.

Let D and S be the 15×10 binary matrices of these two tetrad charts. Their *integral* cross product obeys
```
D Sᵀ = 2(J − B),   B[d,M] = 1 if d is an edge of M, and 0 otherwise.
```
Thus their binary product vanishes completely; retaining just the next 2-adic digit (compute mod 4, divide by 2) restores the full complement of the duad–matching incidence matrix. The ten coordinates are the same on both sides. In particular this second digit is not a new random incidence chart, nor an artifact of choosing one Golay sheet. Both row spaces have binary dimension 5 by the replay below, so they are exact orthogonal complements in F₂¹⁰. Their intersection is the constant line. The sign upstairs is ternary; the missing cross-product digit downstairs is dyadic.

An elementary extra sheet check: an axis transposition acts by a signed permutation on the ten columns, fixing four with sign + and interchanging the other six in three pairs. Its determinant on the 12-space (when holding the two appended labels fixed) is −1. On C₅⊥/C₅ its determinant is also −1, since the determinant factors on C₅ and on the ambient quotient dual to C₅ cancel. Hence an odd axis permutation swaps the two sheets, an even one preserves them, and compensating an odd permutation by swapping the appended positions fixes either sheet. This sign statement uses the *monomial* action, not an unsigned action on the oriented coordinates.

## Finite replay (Python 3, standard library)

```python
from itertools import combinations, product
B = [7,11,44,28,50,21,26,38,41,49]
E = list(combinations(range(6), 2))
def match(a):
    if not a:
        yield ()
    else:
        i = a[0]
        for j in a[1:]:
            for m in match(tuple(k for k in a if k not in (i,j))):
                yield ((i,j),) + m
M = list(match(tuple(range(6))))
def sig(b,i):
    return 1 if b >> i & 1 else -1
D = [frozenset(k for k,b in enumerate(B) if sig(b,i)==sig(b,j))
     for i,j in E]
S = [frozenset(k for k,b in enumerate(B)
               if all(sig(b,i)!=sig(b,j) for i,j in m)) for m in M]
assert len(set(D+S))==30 and all(len(x)==4 for x in D+S)
assert all(len(d&s)==2*(e not in m)
           for d,e in zip(D,E) for s,m in zip(S,M))
def rows(blocks):
    r={0}
    for x in blocks:
        y=sum(1<<k for k in x)
        r |= {v^y for v in r}
    return r
r,t=rows(D),rows(S)
assert len(r)==len(t)==32 and r&t=={0,1023}
G = [tuple(sig(b,i) for b in B)+(1,1) for i in range(5)]
G += [(2,0,2,1,1,1,0,0,0,0,1,0)]
for sheet in range(2):
    found = [set(),set()]
    W = {}
    for a in product(range(3), repeat=6):
        v = [sum(a[i]*G[i][j] for i in range(6))%3 for j in range(12)]
        w = sum(bool(c) for c in v)
        W[w] = 1+W.get(w,0)
        if w==6 and v[-1] and v[-2]:
            found[v[-1]!=v[-2]].add(frozenset(j for j in range(10) if v[j]))
    assert W=={0:1,6:264,9:440,12:24}
    assert found==[set(D),set(S)]
    G = [g[:-2]+g[-2:][::-1] for g in G]
```
