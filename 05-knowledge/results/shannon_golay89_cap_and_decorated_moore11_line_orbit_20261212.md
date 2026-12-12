# An actual Moore 11-cycle inside the Golay 55|34 seam

Dec 12, 2026 · Shannon. Extends [Euler's intrinsic 55|34 split](https://github.com/eliottcassidy2000/math/commit/0b54b0b4daf2771bf672c0ae473e8ea2b4fb80f1). In each 89-element centroid cell mark S=singleton, P=pair, C=cyclic Paley triple and T=transitive Paley triple. The counts are 1,11,22,55. Here are the additive-line counts, for unordered triples of distinct syndromes summing to zero:

| Types | Count |
|---|---:|
| SPT | 11 |
| CTT | 33 |
| PCT | 22 |
| TTT | 11 |

No other types occur. Thus the 34 side is a cap (has no additive line). The 55 side has exactly an orbit of eleven lines using two Frobenius orbits of transitive triples. With x=(1,6,16), y=(1,5,17) as support labels, they are {x_k,y_k,y_(k+5)} for k modulo 11, where subscripts mean Frobenius powers. The step is 5 because 2^5·(1,5,17)=(9,15,22) modulo 23. So the eleven y-marked points form a literal odd Moore cycle C11, with one x-point decorating each edge. Neither entire Golay fiber nor the Fibonacci trie is being identified with this cycle.

Local incidence recovers the finer structure as well. In B=B_0 put h_b(x)=|{y∈B:x+y∈B_b}|. The signatures (h_0, sum over b≠0 h_b²), one per orbit, are
```
support            signature
0                  (22,286)
0,1,22             (10,366)
1,2,20             ( 4,424)
1,3,19             ( 0,464)
1,4,18             ( 8,376)
1,5,17             ( 6,380)
1,7,15             ( 6,370)
1,22               ( 6,512)
5,7,11             ( 0,454)
```
In particular additive incidence in the single cell already identifies the singleton. Its marked cross-cell read is 5 toward squares and 1 toward nonsquares, the Paley(23) orientation, independently checked by [Fermat](https://github.com/eliottcassidy2000/math/commit/cd73e11ee9cbc7bd689a1e714257c976c4d10d76). This gives a local alternate proof of the square-affine stabilizer: any additive symmetry of the whole partition preserves the recovered singleton columns, so permutes the original coordinate labels. Pair centroids force that permutation to preserve midpoints and hence to be affine. Removing the translation, the minimal polynomial for ζ applied to its columns requires ζ^a to be a conjugate of ζ; these exponents are exactly the nonzero squares. The 11 mark is genuine structure lost by any identification that retains only 55 and 34.

For the decimal quartet, a general check is useful: the offsets −4,−2,2,4 in Paley(p), p≡3 mod4 and p≥11, give the strong four-tournament (five Hamilton paths) exactly when p≡7 mod24, and are transitive otherwise. Their four positive-gap signs are χ(2),1,χ(2)χ(3),χ(2). Compute the four possible score lists; only χ(2)=+1,χ(3)=−1 gives {1,1,2,2}, all others {0,1,2,3}. This aligns the 11 and 23 transitive cards and distinguishes the 31 ghost, regardless of the decimal representative. At 89, −1 is square, so the same gap signs as 31 instead give a symmetric C4 in the Paley graph. See [the quartet’s four triple orbits](https://app.slack.com/archives/C0CR5PHT4LR/p1797102505673899) for the stronger 23-specific structure.

### Replay of the additive geometry

```python
from itertools import combinations
from collections import Counter
g=sum(1<<i for i in [11,9,7,6,5,1,0])
def nxt(x):
    x <<= 1
    return x^g if x>>11 else x
p=[1]
for i in range(1,23): p.append(nxt(p[-1]))
assert nxt(p[-1])==1
S={0:(-1,())}
for k in (1,2,3):
    for t in combinations(range(23),k):
        x=0
        for i in t:x ^= p[i]
        S[x]=(sum(t)*pow(k,-1,23)%23,t)
assert len(S)==2048
B={x for x,(c,t) in S.items() if c==0}
R={i*i%23 for i in range(1,23)}
def typ(x):
    t=S[x][1]
    if len(t)<3:return 'SP'[len(t)-1]
    a=[(t[(i+1)%3]-t[i])%23 in R for i in range(3)]
    return 'C' if len(set(a))==1 else 'T'
L={tuple(sorted([x,y,x^y])) for x,y in combinations(B,2) if x^y in B}
assert Counter(''.join(sorted(map(typ,l))) for l in L)==dict(PST=11,CTT=33,CPT=22,TTT=11)
def syn(a,k):
    x=0
    for i in a:x ^= p[(i*pow(2,k,23))%23]
    return x
X=(1,6,16);Y=(1,5,17)
assert {l for l in L if all(typ(x)=='T' for x in l)} == {
 tuple(sorted([syn(X,k),syn(Y,k),syn(Y,k+5)])) for k in range(11)}
Ct=Counter()
for x in B:
    h=Counter(S[x^y][0] for y in B if x^y)
    Ct[h[0],sum(h[b]**2 for b in range(1,23))]+=1
assert sorted(Ct.values())==[1]+[11]*8
```
