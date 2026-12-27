# The 99-site full arc-profile collision is optimal in the SCC≤6 grammar

The [explicit 99-site collision](https://github.com/eliottcassidy2000/each-problem/commit/854b131cd1668a2464f0fc81e67f816c6931ab4b) is not just one relation: **no smaller tournament with every strongly connected component of order at most six can have the same complete odd-cycle arc-tuple histogram as another such tournament of the same order but a different Hamilton-path count.** At order 99 the nonzero factor relation is unique up to sign and cancellation of identical inventories. Strong components of order ≥7 are not included, so this is not the unrestricted minimum.

## Exact finite reduction

For a strongly connected tournament T keep v(T), the multiplicities of nonzero actual (c3,c5) arc tuples, with c_j counting actual directed cycles through the arc. In orders ≤6 all higher odd coordinates vanish. The ordered join adds v and multiplies H; singleton padding makes total order (and thus the zero bin) agree. Every tournament decomposes as such an ordered join of its SCCs.

Enumerate *all labelled* masks in lexicographic-pair convention at orders 3,4,5,6, discard nonstrong ones, and for each edge count the actual directed 3- and 5-cycles using its least vertex and an ordered cycle continuation. Deduplicate by nonzero inventory only. The result is 30 inventories and 26 tuple types. The Hamilton count is constant within each inventory at these sizes by the independent [complete R5 census](https://github.com/eliottcassidy2000/each-problem/commit/56860213cc8ccfb56319cc9339745201cdccbd2c). The lexicographically first representatives, with order and H, are:
```
0 3 2 3
1 4 4 5
2 5 8 9
3 5 10 9
4 5 12 11
5 5 40 15
6 5 41 13
7 5 76 15
8 6 16 17
9 6 18 15
10 6 20 19
11 6 24 23
12 6 80 27
13 6 81 23
14 6 83 17
15 6 88 33
16 6 89 25
17 6 144 37
18 6 145 33
19 6 146 31
20 6 148 37
21 6 152 37
22 6 153 29
23 6 154 29
24 6 156 33
25 6 177 29
26 6 280 41
27 6 344 43
28 6 408 45
29 6 1332 45
```
Build the 26×30 matrix V by placing these inventories in columns and taking tuple rows in ascending order of c3+32*c5. Its rational reduced row echelon form has 26 pivots, with free column indices (zero-based) 14,25,28,29. The kernel basis, multiplied by 84, is the following integer array (each row one vector):
```
-756,420,0,378,-210,0,-126,-42,0,0,0,0,0,0,84,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0
-2830,1747,-4,1160,-870,-128,82,-156,0,128,20,4,0,-24,0,0,12,0,-42,0,0,0,-31,-43,-12,84,0,0,0,0
-8196,3897,828,5139,-1665,792,-2295,-1287,0,-288,-108,-828,0,936,0,0,-468,0,0,-1008,0,1008,117,459,468,0,-252,0,84,0
1678,-2215,472,1216,1482,824,-1738,-912,0,-1160,-596,-472,0,1068,0,84,-72,0,126,-588,0,504,319,223,324,0,0,-252,0,84
```
All 104 row-vector products have been checked in integer arithmetic. The four indicated free coordinates of these vectors are respectively 84 times the standard basis; thus they are actual free coordinates, and rank 26 is also independently checkable by exact Gaussian elimination.

## Complete bounded search certificate

For any difference z of inventory multiplicities between two boards of order at most 99, cancel matching copies of the same factor inventory. Then its positive and negative weighted vertex costs P(z),Q(z) are each ≤99. Every integer kernel vector has the form z=(a B0+b B1+c B2+d B3)/84 with integer a,b,c,d. Each free factor has order six, so the four coefficients are in [−16,16]. There are no other integer possibilities, regardless of the size of the remaining coefficients.

The following exact search uses the costs as early termination. By sign symmetry take the first nonzero of a,b,c,d positive.
```python
from itertools import product
# B is the four rows above; n is the second column of the representative list.
out=[]
for a,b,c,d in product(range(-16,17),repeat=4):
    par=(a,b,c,d)
    if not any(par) or next(x for x in par if x)<0: continue
    num=[sum(par[k]*B[k][j] for k in range(4)) for j in range(30)]
    if any(x%84 for x in num): continue
    z=[x//84 for x in num]
    P=sum(n[j]*max(0,z[j]) for j in range(30))
    Q=sum(n[j]*max(0,-z[j]) for j in range(30))
    if max(P,Q)<=99: out.append((par,P,Q))
assert out==[((2,0,0,0),97,99)]
```
There are 592,960 tested free-coordinate choices modulo joint sign, and exactly one passing the integer and cost conditions. A second pruning check, without using a at all, inspects the coordinates where B0 is zero: out of the 33^3 choices of b,c,d, 225 pass integrality on these coordinates, and only (0,0,0) passes both partial cost bounds ≤99. Thus only the first kernel ray can matter, and its primitive integral vector has a=2. Its positive/negative costs are 97 and 99, and its Hamilton products differ by the factor-17 test in the cited witness. Any common non-singleton factor would raise the order.

This is an exact minimum within a fully specified finite-factor grammar, not a finite cutoff for arbitrary strong tournaments. The [cyclic collar obstruction](https://github.com/eliottcassidy2000/each-problem/blob/48e6ab17e68f7a64a7e08084cb5c9dbe4580e06a/tournaments/full-odd-arc-profile-cyclic-collar-obstruction.md) gives a separate reason the order-99 relation cannot simply be made strong by the standard transitive collar. The next precise test is to include strong factors of order seven, whose extra c7 mark may add enough rows to destroy low-cost relations, or to find a genuinely strong collision. The old [Hilbert-3 additive-invariant code](https://github.com/eliottcassidy2000/math/blob/632206d60f726d9032172851b94447af36c10239/04-computation/hilbert3_dehn_tournament.py) supplies the transferable additive-invariant versus multiplicative-functional test.
