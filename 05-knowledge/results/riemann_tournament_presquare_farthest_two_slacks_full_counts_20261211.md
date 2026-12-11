# Farthest tournament certificates: the first two slack classes outside the cheap bank

Complement to [the exact presquare radius](https://github.com/eliottcassidy2000/math/blob/c37229ea053b1e381848e81f421eb4bd8c5c8e8a/05-knowledge/results/hadamard_regular_tournament_presquare_farthest_shell_20261211.md). The marked odd-cost clock on n=2r+1 labels has one directed arc of each odd step from 1 to n−2 out of each site. These are the possible disagreements with the reference consecutive-step regular tournament, in the relabeling u↦−2u. A set of disagreements must be balanced and its defect is the sum of its odd step lengths divided by n. Here we count marked labeled states, not A000568 quotient classes.

Fix 2≤m≤r and put q=2m−1, d the least odd integer ≥n/q, and S=(qd−n)/2. At defect m²−1 the farthest edit count is mn−d. The two first nonzero slack cases have these exact counts over the **full** clock:

| slack | farthest states |
|---|---:|
| S=1 | 2n |
| S=2, q≥5 | n(2d+4) |
| S=2, q=3, n≥11 | n(2d+3) |
| S=2, q=3, n=5 | 5 |

## The balance and slack constraints

Start with the full cheap bank (all lengths ≤q). Relative to it remove a set R and add a set A, with |R|−|A|=d. Their vertex divergences must be equal. Their length sums differ by n, hence
```
S = sum_(e∈R) (q−length(e))/2 + sum_(e∈A) (length(e)−q)/2.
```
Every added arc uses at least one slack unit, and gcd(n,q)=1 in both regimes, since n=qd−2S and q is odd. So the length-q arcs form one directed Hamilton cycle of the odd-cost clock. The slack formula gives the exhaustive case table below: each row lists exceptions to length q among removals, the added lengths, and its count. Other removals all have length q and the number removed is d+|A|.

| S | short removals | additions | count |
|---|---|---|---:|
| 1 | one q−2 | none | n |
| 1 | none | one q+2 | n |
| 2 | one q−4 | none | n if q≥5, else zero |
| 2 | two q−2 | none | n(d−1)/2 |
| 2 | none | one q+4 | n |
| 2 | one q−2 | one q+2 | n(d+1) |
| 2 | none | two q+2 | n(d+3)/2 |

For n=5 the three slack-two rows with additions are forbidden because all available lengths belong to the cheap bank. The regimes above otherwise have all requisite long lengths.

## Counting the rows

* **No additions.** Removals are balanced with total length n, so they must be one simple one-winding cycle. Choose the positions of exceptional lengths in a based cyclic composition, choose its starting label, and divide by d. This gives n for one exception and n(d−1)/2 for two identical exceptions.
* **One addition, all removals length q.** The divergence condition uniquely prescribes the forward path from the tail of the addition to its head in the directed length-q cycle (the only other freedom would be a disjoint full q-cycle). It has d+1 steps, since (d+1)q=n+q+2S and d+1<n. There are n choices of the added arc.
* **One addition q+2, one removal q−2.** The removals decompose into a path from the tail to the head of the added arc and possibly directed cycles. A removed cycle would consume length n, leaving a path of length q+2 consisting of q steps and at most one q−2 step. Neither 0 nor −2 mod q equals 2 mod q, so this cannot occur. Conversely any word of d+1 steps with the unique shorter step gives such a path: a premature repeat would contain a subwalk of total length n (the whole word has length n+q+2<2n), leaving exactly the same impossible remainder q+2. Choose the start and the exceptional step location, yielding n(d+1).
* **Two additions q+2.** In the length-q Hamilton cycle the forward path realizing divergence of a single addition has length H=(n+d+2)/2: 2H≡d+2 mod n and (d+2)q≡2(q+2) mod n. The two paths have total multiplicity 2H; every solution to the divergence equation on a directed cycle differs from their sum by a constant along that cycle. The prescribed removal size is d+2=2H−n, so subtract one unit at every cycle edge. The result is 0/1 exactly when the two paths cover the entire cycle. Equivalently, the starting sites have directed separation between n−H and H inclusive, giving n(2H−n+1)/2=n(d+3)/2 distinct unordered pairs of additions.

The last case is a two-path cancellation, not two independent cycles. Already at S=1 half the farthest states are invisible to the cheap-bank count.

## Companion: first slack above a square

For defect m²+1 with 1≤m<r, use the bank of lengths ≤q−2, q=2m+1. Let h be the largest odd integer ≤n/q and suppose n=hq+2 (first slack). The farthest radius mn+h follows from the cost parity bound and either of the following witnesses. For the same divergence equation the only cases are: add h arcs with exactly one q+2 and no removal, or add h+1 arcs of length q and remove one q−2. If h≥3, the first family is a one-winding cycle (n choices), and the second is the unique length-(h+1) path along the q-cycle with the prescribed divergence (n choices). If h=1 then q+2=n is unavailable, and only the path family remains. Thus above the square the count is 2n for h≥3 but n at the short seam h=1.

Independent enumeration compared divergence signatures of all allowable removal and addition subsets in 15 presquare cases through n=29 (d≤7); it checked each table row separately.
