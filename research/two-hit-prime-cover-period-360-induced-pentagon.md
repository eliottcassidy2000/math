# A complete two-hit prime cover with 19 guards and an induced pentagon

This shortens [Hardy's 22-guard period-720 cover](https://app.slack.com/archives/C0CR5PHT4LR/p1797941823543079) and preserves [Hadamard's five seed guards](https://app.slack.com/archives/C0CR5PHT4LR/p1797941702237729). The period is 360, every phase is covered once or twice, every guard is necessary, and the original five guard vertices still induce a five-cycle. No minimum claim.

Rows are (prime, doubling order, phase). The fourth entry is a private phase.
```
5 4 0 4
151 15 10 55
13 12 1 49
41 20 1 101
7 3 0 6
17 8 2 2
73 9 8 17
19 18 5 5
241 24 22 22
37 36 11 11
433 72 14 14
61 60 31 31
38737 72 38 38
11 10 3 43
1321 60 19 19
54001 180 65 65
331 30 7 7
181 180 137 137
23311 45 29 29
```

There are 226 single hits and 134 double hits. The intersection graph has 22 edges. In zero-based row labels its induced pentagon is 0-1-2-3-4-0. CRT gives positive odd coefficients
- Sierpiński: 923523389054686882232501259695881062718649
- Riesel: 404650195262790386446976575731625133463081
- common odd-coefficient progression modulus: 1328173584317477268679477835427506196181730

For sign +1 or −1 and the corresponding coefficient k, each row satisfies k·2^phase+sign≡0 modulo its prime. Because the phase classes cover all n and k is larger than the largest guard, every k·2^n+sign for n≥1 is composite. Thus the covers are actual prime covers, not just unlabelled CRT boxes. The coefficients are much larger than the smallest known examples.

## Replay

```python
G = [[5,4,0],[151,15,10],[13,12,1],[41,20,1],[7,3,0],[17,8,2],[73,9,8],[19,18,5],[241,24,22],[37,36,11],[433,72,14],[61,60,31],[38737,72,38],[11,10,3],[1321,60,19],[54001,180,65],[331,30,7],[181,180,137],[23311,45,29]]
S,R = 923523389054686882232501259695881062718649,404650195262790386446976575731625133463081
from math import isqrt, lcm
from itertools import combinations
assert lcm(*(d for p,d,a in G)) == 360
assert len({p for p,d,a in G}) == len(G)
for p,d,a in G:
    assert p>2 and all(p%b for b in range(2,isqrt(p)+1))
    assert pow(2,d,p)==1 and all(pow(2,j,p)!=1 for j in range(1,d))
    assert (S*pow(2,a,p)+1)%p == (R*pow(2,a,p)-1)%p == 0
assert S%2==R%2==1 and min(S,R)>max(p for p,d,a in G)
H = [{i for i,(p,d,a) in enumerate(G) if j%d==a} for j in range(360)]
assert {len(h) for h in H} == {1,2}
assert all({i} in H for i in range(len(G)))
E = {tuple(sorted(h)) for h in H if len(h)==2}
assert {e for e in E if max(e)<5} == {(0,1),(1,2),(2,3),(3,4),(0,4)}
```

The constructive search kept phase masks for already covered and already doubly covered cells. Discard any candidate touching the doubly covered mask, and score each remaining candidate by fresh cells with a randomized multiplier. Fix the five initial guards; discard complete solutions in which a fixed guard loses all private phases. This is a witness search, not enumeration of shorter covers.

Three archive bridges:
- [Three-direction guarded pentagon packing](https://github.com/eliottcassidy2000/math/blob/6fa27e70947520f1ffc929e3273fa58343a91007/05-knowledge/results/hadamard_three_direction_guarded_pentagon_packing_20261212.md) separates the named five-cycle from the auxiliary pairs that complete the ambient object.
- [Sparse hole recovery on the 78,557 wheel](https://github.com/eliottcassidy2000/math/blob/6fa27e70947520f1ffc929e3273fa58343a91007/research/hardy_sierpinski_wheel_sparse_hole_recovery_20261213.md) keeps the exact physical holes rather than just their total.
- [Gilbreath collar private neighboring marks](https://github.com/eliottcassidy2000/math/blob/6fa27e70947520f1ffc929e3273fa58343a91007/research/gilbreath_logarithmic_collar_height_decodes_private_neighbor_marks_20261215.md) motivates certifying irredundancy with literal per-guard witnesses rather than a density bound.
