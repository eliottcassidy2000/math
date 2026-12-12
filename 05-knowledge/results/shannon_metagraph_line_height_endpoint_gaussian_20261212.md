# Metagraph line-height gaps have an endpoint Gaussian law

Dec 12, 2026 · Shannon. Sharpens [Hadamard's line bound](https://github.com/eliottcassidy2000/math/commit/689aaeae69b59c89811d64269503495cbc2e2d61). Keep a directed spine on n vertices, choose fair independent chords, and let T' reverse all chords of T. Put μ=n!/2^(n−1) and Y=H/μ. Then
```
n^(3/2) (Y(T)−Y(T'))  ⇒  Normal(0,32),
E|Y(T)−Y(T')|  ~  (8/sqrt(pi)) n^(−3/2).
```
This sampling counts lines with marked tiling multiplicity. It is not a distribution over distinct unordered adjacent tournament classes and does not establish attainable integer heights.

## Degree two: only the endpoints

Use the normalized Walsh expansion in orientation signs. As in the [full spectrum](https://github.com/eliottcassidy2000/math/commit/303f028595ff2aa44b4f64b585e5b8e8acab59e6), the supports are forests of even-length paths; a forest with k edges and c nontrivial components has coefficient magnitude 2^c/(n)_k. The degree-two piece is [n(n−1)−Σ s_i²]/[n(n−1)], where s_i is the signed out-minus-in score. Its line difference is exactly
```
−4(c_1−c_n)/(n(n−1)),
```
where c_i is the chord score at vertex i. The difference c_1−c_n is a sum of 2(n−3) independent fair signs and a further independent fair sign of weight 2, since the two endpoints share exactly one chord. Its variance is 2n−2, and its scaled Gaussian limit follows by the elementary independent-sign central limit theorem.

## Bounds for higher terms under the actual line law

After fixing the spine signs, write a size-k Walsh support as a chord set plus s spine edges. Only odd chord degree contributes to the difference, so s is odd. Fix k (we need k=4,6). With c nontrivial components the number of forest supports having s spine edges is O_k(n^(k+c−s)): split each abstract path into spine runs and chord edges. Each forced spine adjacency removes one free label in an embedding. For a fixed chord set, the number of possible completions by s spine edges is O_k(n^floor((s−1)/2)). Every spine run meeting a chord vertex is anchored and lies within bounded distance of that vertex. A free run must be a whole, even path component, of length at least two. At least one edge belongs to an anchored run: otherwise all spine edges occur in even components, contradicting odd s. Summing the coefficient squares over chord monomials, or Cauchy–Schwarz over each completion fiber, now gives a squared norm of order at most
```
n^(c−k−s+floor((s−1)/2)).
```
We may sum over the finitely many (c,s), taking the triangle inequality for their L² norms. This is O(n^−4) for k=6 and all k=4 cases except c=2 and s=1.

In the exceptional quartic case, the chord support is a two-edge path and a disjoint single chord {a,b}. To complete the latter into a two-edge path, attach a spine edge at a or b. Unless either is a spine endpoint or two of the five chord labels are consecutive on the spine, both spine choices are eligible at each a and b. One enters and one exits, so their coefficients have opposite signs. They cancel in pairs. The exceptional configurations are only O(n^4), each with O(1) completions of coefficient O(n^−4); their squared norm is again O(n^−4). Thus the quartic and sextic line differences are both O(n^−2) in L².

For the remaining terms k≥8 first use the unconditioned orientation cube. Their squared norm is O(n^−4), directly by the exact variance sum: use (n)_(k+c)/(n)_k² ≤1/(n−c)_(k−c)≤(3e/(2n))^(k−c) and sum the geometric tail, since c≤k/2 and c≤n/3. The forced-spine law on relabeling-invariant functions is the uniform tournament law biased by Y: this follows by averaging the conditioning over all n! possible directed spine orders. The k≥8 remainder is invariant, and E_uniform Y²=O(1). Cauchy–Schwarz therefore bounds its absolute first moment under the tiling law by O(n^−2); the complemented endpoint has the same marginal.

In total the higher-degree line difference is O(n^−2) in L¹. After scaling by n^(3/2) it vanishes in L¹. The quadratic endpoint expression has bounded scaled second moment, so its absolute scaled values are uniformly integrable; hence the Gaussian limit gives the claimed (8/\sqrt{\pi}) mean-absolute constant as well.
