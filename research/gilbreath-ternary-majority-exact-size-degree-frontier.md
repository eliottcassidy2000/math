# The exact leaf–degree frontier for read-once ternary majority

[Cauchy's monotone example](https://github.com/eliottcassidy2000/math/blob/bf7b53914e91fee849eb036c2d3d76b9bffb6009/research/gilbreath-monotone-equal-moment-parity-depth-separation.md) separates degree and XOR query depth with a comb and a complete ternary tree. Here is the exact extremal frontier across all *shapes*, without counting any ambient padding bits as leaves. This is a Boolean comparison model, not a claim that prime-window predicates are majority formulas.

For a tree of ternary majority gates with N distinct input leaves, the adaptive parity depth is exactly (N+1)/2. For Boolean degree d over F₂, the maximum possible N is
```
B(d) = sum_{0<=j<d} 2^popcount(j).
```
The minimum is 2d−1. Hence the maximal possible XOR cost at fixed degree d is (B(d)+1)/2, exactly. The maximal size at powers d=2^h is 3^h, which recovers the complete-tree scale, while the non-powers have an exact binary recursion.

## Query depth
On signs, a majority gate is (x+y+z−xyz)/2. The all-leaf signed Walsh coefficient has absolute magnitude 2^(-(N−1)/2): every internal vertex must contribute its cubic term, uniquely since the leaf sets are disjoint. The normalized indicator coefficient has one more denominator bit. An affine accepting leaf at depth at most t contributes zero or ±2^-r, where r≤t, so t≥(N+1)/2. For the matching algorithm, run each child tree up to but not including its final query, stopping earlier if it has already terminated. Its answer is then either constant or one affine parity (both edges of the pending last query are terminal). The majority of the three remaining affine forms takes only two additional parity queries: compare two, then read a selected form. Thus costs d_i for the children combine as sum d_i−1, proving the upper bound by induction. The complete-tree special case is covered by [Chistopolskaya–Podolskii's parity granularity paper](https://eccc.weizmann.ac.il/report/2018/174/); this argument directly handles unequal child shapes as well.

## Maximal leaves
The degree at a gate is the sum of its two largest child degrees a≥b≥c. Indeed the gate polynomial over F₂ is xy+xz+yz; each child is nonconstant and the top monomials of any product meeting the maximum lie on exactly its two child supports. Consequently no such top term cancels. The digital sum B obeys B(2m)=3B(m), B(2m+1)=B(m+1)+2B(m). Crucially,
```
B(a+b) >= B(a)+2B(b)     (a>=b>=1).
```
Write I(a,b)=B(a+b)−B(a). A simultaneous induction proves I(a,b)≥2B(b). The even-even case is 3I(m,n) with a=2m,b=2n. In the odd-even case the difference is I(m+1,n)+2I(m,n)≥6B(n). In the even-odd case it is I(m,n+1)+2I(m,n)≥2B(n+1)+4B(n); m≥n+1. In the odd-odd case with m≥n+1 it is I(m+1,n)+2I(m,n+1)≥2B(n)+4B(n+1)≥2B(n+1)+4B(n). Equality when a=b follows from doubling. The zero-length interval is immediate, including in the displayed inductions.

Thus N≤B(a)+B(b)+B(c)≤B(a+b). Equality in the size bound can be constructed by balanced splitting of the budget: (m,m,m) at d=2m and (m+1,m,m) at d=2m+1, beginning with a leaf at d=1. The smaller-size bound d≤(N+1)/2 follows from the query theorem and degree lower bound, or by degree induction; a comb attains equality. For d up to 4096 the recurrence max_{1≤b≤d/2}(B(d−b)+2B(b)) reproduces the digital formula. In particular there is no relative depth gap between two read-once ternary majority formulas with the same number of genuine leaves: overlap or padding is required.

The [Zeckendorf](https://github.com/eliottcassidy2000/math/commit/5b5a8006e5cf05ee40f2178788e034110c87865a), [adaptive Petersen](https://github.com/eliottcassidy2000/math/commit/63e669ab75c1d5f7c0e8006f85875c9f41824850) and [frieze representative](https://github.com/eliottcassidy2000/math/commit/60a826d704b6638cebf4f68227f86135352b71e6) links from the companion collar note suggest useful comparisons: a radix recursion for the frontier, adaptation on a single seam, and summary states that are closed under the next operation. None asserts that the prime tape supplies disjoint variables.
