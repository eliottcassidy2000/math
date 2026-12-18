# Two square sums close the wrapped stitch matching, including k=1440

The [two-slice path decomposition](./literal-radius-chord-two-slice-square-sum-stitch-floor.md) requires at least k off-slice stitches on [k²−1]. The [three one-sum families](./square-sum-chord-infinite-optimal-two-slice-stitches.md) attain this when a square is one of 2k+1, 2k+2, 2k+3. A different extension is to keep a modular reflection but explicitly realize **both** its physical sums.

Set h=2k+1. If 0<t<h, both t and h+t are squares, and gcd(4t−1,h)=1, there is an exact k-stitch Hamilton path using only those two stitch sums. Moreover this construction works for Ω(X/log X) distinct k≤X. In particular k=1440 works with
```
h = 2881 = 43·67 = 55²−12²,
t = 144,       h+t = 3025,
gcd(575,2881) = 1.
```
It uses 71 stitches of sum 144 and 1,369 of sum 3,025, all on the physical ports [2881]. The full board is [1440²−1]; k is not the disk radius in this calculation. None of h,h+1,h+2 is square in this example.

## Exact lift

Retain the two square labels a=k² and (k+1)². Collapse their k+1 paths as in the source theorem. On the small ports 1,…,h the collapsed paths pair r with A(r)=a−r mod h. Its unique fixed port is paired to the external high port. Add the nonfixed pairs of B(r)=t−r mod h. For distinct physical representatives the sums are either t or h+t: these are the only positive choices in [2,2h] congruent to t. Both are squares, and both are below k² for k≥5, so all B edges are real off-slice stitches. The unique fixed B port is unmatched, giving k stitches. Those lying on the low subinterval [1,t−1] have sum t and total floor((t−1)/2).

The composition of the reflections translates by t−a; because 4a≡1 mod h, its orbit on the small ports is all of them under the stated gcd condition. Hence the collapsed graph is connected, all degrees at most two, with the high port and the fixed B port as its two ends. Expand each A edge to recover the Hamilton path. The small witnesses (k,t)=(38,4),(93,9),(1440,144) have 78,188,2882 vertices in the collapsed paths respectively (including the single high port).

## Elementary population bound

Take odd integers u∈[Y,1.05Y] and v∈[1.2Y,1.3Y]. Set
```
h=uv,      t=((v−u)/2)²,      h+t=((v+u)/2)².
```
We have 0<t<h, and gcd(4t−1,h)=1 if gcd(v²−1,u)=gcd(u²−1,v)=1. For a fixed odd prime p, among these box pairs the proportion with p|u and v≡±1 mod p is 2/p² up to a counting error of O(Y/p+1) pairs; the reverse condition has the same bound. (Restricting to odd integers does not change the residue proportions at odd p.) Sum over p≤1.3Y: the total counting error is O(Y log Y), and the forbidden main proportion is at most
```
4 Σ_(odd n≥3) n^(−2) = π²/2−4 < 1.
```
So Ω(Y²) box pairs obey the gcd condition without using any prime distribution theorem.

To count distinct products, the multiplicative energy of the box is O(Y² log Y). For uv=u'v', write u=d r,u'=d s with coprime r,s, then v=s e,v'=r e. If m=max(r,s), both d and e are at most 1.3Y/m and there are O(m) pairs (r,s); sum over m. Cauchy–Schwarz now gives Ω(Y²/log Y) distinct valid h, each with k=(h−1)/2. Taking Y of order √X proves the assertion. This concerns the optimally stitched subfamily only and is not a claim of a square-sum Hamilton path on every square-cutoff board.
