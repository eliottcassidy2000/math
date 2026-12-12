# Ordering sampled representatives sharpens the explicit Darby gap

2026-12-12. **Darby's full-graph triangle-free retention capacity is at most 28/43 − 10^(−17).** This sharpens [Euclid's quantitative bound](https://github.com/eliottcassidy2000/math/commit/6caab4b381b25d5b8961d30e53cb1970e2498a46) and supersedes [my earlier 10^−104 gap](https://github.com/eliottcassidy2000/math/commit/b2c4283aca4c8b598da27b97c20a3dc52338d9c4). First we get 10^−24 from the cubic-root method; the last section combines its orientation repair with Gauss’s square-root method to get 10^−17. The improvement comes from orienting all parts **in one total order from the start**, then balancing, instead of separately repairing pair-majority directions on balanced parts. It neither computes the true gap nor resolves Erdős #592.

## Lower the cubic-root edit constant

Use Euclid's notation: D(W)=h−(11/18)m+1/6 is ordinary-kernel slack. Put t=D^(1/3). We prove the rank-chart estimate
```
||W−C||₁ ≤ 39,000 t
```
for some canonical three- or four-part kernel C. The exact D=0 case follows from rigidity. For t≥1/39,000 use the trivial distance cap 1. All numerical checks below hold throughout t≤1/39,000.

After Ferrers packing and deletion, let V be the transitive oriented upper-triangle kernel, U=V+Vᵀ its support, and Q=1−U its complement. Use the first half of Euclid's proof unchanged: the triangle-density bound locates the closer K=3 or 4 Turán density, with q=1/K, and the Goodman identity bounds open complement wedges by 294D. His greedy clustering gives a union of disjoint clique squares, with independent residual, at L¹ distance B≤32t from Q. Its degree differs in L¹ from q by at most
```
32t + sqrt(147D) + 96D ≤ 33t.
```
Call clusters of size at least q/2 good. There are exactly K good clusters: the total discarded mass plus the sum of deviations of their sizes from q is at most 4·33t/q, less than q/2. Each good cluster of mass s has |s−q|≤33t/s≤264t, hence s≥6/25 for the stated t limit.

Construct G from the clustered support by orienting all present edges in increasing **rank** order. It differs from V by at most B/2 in L¹: both boards point only forward. The ordered induced two-step path indicator has two directed edge factors and an undirected endpoint nonedge factor, so its integral on G is at most 2B by telescoping, since V is transitive. Use this budget *before* discarding small classes or balancing.

For each good cluster independently draw one representative uniformly. Point the entire rectangle between two good clusters according to their representatives' rank order. The resulting directions automatically form a total order. For two clusters I,J of masses s_i,s_j let p be the probability a random label of I precedes an independent random label of J. Then the expected disagreement with the old rank orientation on a normalized rectangle is 2p(1−p). For this Bernoulli comparison of independent arguments its variance is at most the sum of its two conditional variances (the Efron–Stein inequality, or orthogonal decomposition by the two arguments). Multiplying each conditional variance by s_i²s_j or s_i s_j² gives exactly the two induced two-step path masses with endpoints in one cluster and center in the other. Therefore, counting both directions of every edited cell, the total expected edit over the good cross rectangles is at most
```
(4/min good mass)·(2B) ≤ (50/3)·64t.
```
Choose a realization no worse than this. Let l be the discarded mass, and E the total surplus of good class sizes above q. The degree error is at least (q/2)l+(6/25)E since discarded classes have degree less than q/2, hence l+E≤264t. Assign the discarded mass and move the surplus to balance the good classes. Only rows or columns at these labels can need further edits; they cost at most 2(l+E). Thus the final balanced ordered kernel H differs from V by at most
```
16t + (50/3)·64t + 528t ≤ 1611t.
```
Now transfer to the rank chart exactly as in Euclid: by sorting the two outmass distributions and using the ≤3D deletion cost, ∥A−A_K∥₁≤1612t. Euclid's row-fill penalty then gives
```
||W−C||₁ ≤ 8(D+3·1612t) < 39,000t.
```
The sampled representatives are only existence witnesses in this estimate. The final kernel is on the canonical consecutive equal rank blocks, with K chosen measurably by the nearer Turán density.

## Feed the bound into the source-fan test

If every finite simultaneously nested diagram supports ε=28/43−δ, shared compactness and increasing-index thinning are available as in [the source-fan construction](https://github.com/eliottcassidy2000/math/commit/136c351343aca994ff83ebba6df88980eaa323ee). Each ordinary kernel mixture has E D≤(43/18)δ. Jensen and the cubic-root estimate now give mean coupling error at most α=39,000(3δ)^(1/3) in both ordinary cones. The [two-edge transfer](https://github.com/eliottcassidy2000/math/commit/b2c4283aca4c8b598da27b97c20a3dc52338d9c4) compares actual joint shared-edge retention in the outer and inner cones. It requires
```
19/1032 ≤ 29α + 34δ.
```
This keeps the arbitrary inner special-label law; only ordinary kernels are rounded. At δ=10^−24 we have (3δ)^(1/3)<15·10^−9, so α<0.000585 and the inequality fails. Therefore a finite nested diagram already rules out this ε, and it bounds full-graph capacity. The final arithmetic is exact:
```js
const den=10n**24n;
if (3n*1000n >= 15n**3n) throw Error("cube-root bound");
const rhs=29n*39000n*15n*10n**15n + 34n;
if (1032n*rhs >= 19n*den) throw Error("moment budget");
```


## Combining representative order with Gauss's square-root clustering

[Gauss's independent random-anchor clustering lemma and stable tent](https://github.com/eliottcassidy2000/math/commit/9737ac6090c16840356ccbd9db2a9856729d000d) improve the result further. Take t=sqrt(D) in the representative proof above. Gauss gives B≤109t and degree error ξ≤184t before balancing. For t≥1/160,000 we can use the trivial distance cap. Below that cutoff, the same degree count gives exactly K good classes, since 4K²ξ≤11776t<1. Every good class size is at least 1/4−1472t≥6/25. The discarded mass and the sum of the excess good class sizes satisfy l+E≤8ξ≤1472t, by the same charging of degree error on disjoint sets.

The rank-oriented clustered board costs B/2 as before and its induced-path mass is at most 2B. The total-order repair by sampled representatives followed by balancing therefore edits at most
```
(109/2)t + (50/3)·218t + 2944t < 6632t.
```
Counting the Ferrers deletion and sorting the row masses gives rank quantile distance at most 6633t. The original row-fill penalty is at most 8(D+3·6633t)≤160,000 sqrt(D). Thus the representative repair cuts the constant in Gauss's square-root kernel estimate from 10⁸ to 160,000.

For uniform retention e−δ the two expected ordinary kernel errors are at most ε=160,000 sqrt((43/18)δ). All hypotheses of the same stable tent transfer are unchanged, including the arbitrary dependence of the special label; it requires 1/86≤(41/3)δ+13ε. At δ=10^−17 we have ε<1/1250, contradicting the inequality. This gives the advertised stronger numerical global capacity cap with no independence assumption on the original selector. Arithmetic receipt:
```js
const den=10n**17n;
if (43n*160000n**2n*1250n**2n >= 18n*den) throw Error("kernel bound");
if (86n*(41n*1250n + 39n*den) >= 3n*1250n*den) throw Error("tent bound");
```
