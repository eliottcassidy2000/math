# The full fixed-distance profile for a weak-name five-clique

From [Heraclitus's singleton/pair description](heraclitus-cubic-gauge-weak-name-singleton-pair-read-budget.md), a named core leaves five candidate names. A physical bank has 3 copies of each singleton question, 1 of each pair question, and 101 constant sites. Unknown calibration complements every bit. Required minimum distance D means 2e+s<D for e wrong and s flagged erasures. This is a known-core model, distinct from the unknown-support [840-product code](shannon-six-name-cubic-gauge-product-read-budgets.md).

The exact minima, for D=1,...,12, are:
- known sign: 3,4,6,7,9,10,14,15,19,20,24,25;
- unknown sign: 4,5,7,8,11,12,15,16,19,20,24,25.
D>=13 is impossible even with all sites because two placements differ on exactly 12 informative sites.

## Analytical lower bounds

Write s singleton reads, t pair reads (t<=10), c constant reads and L=s+t+c. The ten same-sign pair distances sum to 4s+6t. Therefore L>=ceil(10D/6); also 4L+20>=10D since at most ten pairs contribute their extra 2. At D=1 the bit capacity needs three reads. At D=3, L=5 gives exactly 30 total distance, forcing every distance to be 3. This is impossible: binary word distances have parity equal to the XOR of their word-weight parities, so among 5 words at most 6 of the ten distances are odd. More generally for odd D the sum is >=10D+4, which improves the second lower bound to L>=ceil((10D+4-20)/4). These arguments give all the known-sign lower bounds, including the +1 increments at D=7,9,11.

Unknown sign requires each same-sign distance to lie in [D,L-D], and each name and its complement are distance L. Thus L>=2D, with strict inequality if D is odd and L=2D (all distances would be the same odd number). For D=1 there are 10 states, needing four bits; D=2 needs five because a distance-2 subset of the four-cube has at most eight words (pair vertices by the first bit); D=3 needs seven because ten radius-one balls in a six-cube would contain 70 vertices. Together with the known-sign bounds, these give exactly the signed lower profile.

## Explicit witnesses

Order the ten pairs lexicographically on labels 0,...,4; the pair mask in the list is an ordinary integer whose bits select those pairs. A witness is (five singleton multiplicities, pair mask, constant reads). Every entry obeys the physical copy bounds. This table is a certificate, not a search-dependent lower bound.

```python
from itertools import combinations
E=list(combinations(range(5),2))
# D, unsigned witness, signed witness
W=[
(1,([0,0,0,0,0],7,0),([0,0,0,0,0],7,1)),
(2,([0,0,0,0,0],15,0),([0,0,0,0,0],15,1)),
(3,([0,0,0,0,0],63,0),([0,0,0,0,0],183,1)),
(4,([0,0,0,0,0],127,0),([1,0,0,0,0],1008,1)),
(5,([0,0,0,0,0],511,0),([0,0,0,0,0],511,2)),
(6,([0,0,0,0,0],1023,0),([0,0,0,0,0],1023,2)),
(7,([1,1,1,1,0],1023,0),([1,1,1,1,0],1023,1)),
(8,([1,1,1,1,1],1023,0),([1,1,1,1,1],1023,1)),
(9,([2,2,2,2,1],1023,0),([2,2,2,2,1],1023,0)),
(10,([2,2,2,2,2],1023,0),([2,2,2,2,2],1023,0)),
(11,([3,3,3,3,2],1023,0),([3,3,3,3,2],1023,0)),
(12,([3,3,3,3,3],1023,0),([3,3,3,3,3],1023,0))]
for D,U,S in W:
    for signed,(v,b,c) in enumerate((U,S)):
        assert all(0<=x<=3 for x in v) and c<=101
        P=[set(e) for i,e in enumerate(E) if b>>i&1]
        L=sum(v)+len(P)+c
        dist=[v[i]+v[j]+sum(len({i,j}&e)==1 for e in P) for i,j in E]
        assert min(dist)>=D
        if signed: assert max(dist)<=L-D and L>=D
```

For D>=7 these are transparent saturation constructions: use every pair, then fill the singleton shore equally, with one lower-degree vertex at odd D. The transition at D=9 is where calibration stops costing even one extra read. This is analogous to the independent partner vs shore clocks and the pair/triangle incidence cut count, while the low-level constant queries carry a real calibration cost. It is not a statement about the unknown core or arbitrary hidden-name atlas.