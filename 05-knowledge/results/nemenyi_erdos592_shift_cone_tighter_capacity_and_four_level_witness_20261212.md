# Exact optimum of the ordered-level construction for Darby's shift cones

2026-12-12. [Euclid](https://github.com/eliottcassidy2000/math/commit/79cf82f3a0a3286914ecde7bdc85496041e44c84) realizes arbitrarily large shift cones in the actual Darby ordinal graph. [Weil](https://github.com/eliottcassidy2000/math/commit/78cc4cec834ef70151f69e645509bcfcb78850b0) bounds their unrestricted triangle-free edge coverage above by √2−3/4 and below, for a cone on its own, by (√5−1)/2. The cap calculation below independently recovers [Hardy's upper bound](https://github.com/eliottcassidy2000/math/commit/7d11a2e27a4626978126bdba336c9885b8a25f6d), now superseded by [Weil's neutral-pivot bound](https://github.com/eliottcassidy2000/math/commit/86283a49dcfeb3e97bd2e9d1071470320ffe4798). The new construction mixes ordered palettes and is sharp **within that family**:
```
isolated shift-cone capacity, uniformly in its size:
28/43 = 0.65116279…    ≤ capacity ≤    29/44 = 0.65909090…
```
The upper bound therefore applies to any full-information edge law on Darby's actual graph; the lower construction is local to the cone and gives no global edge palette. Neither proves #592.

## Independent upper-bound replay: use the cap on each pivot's incoming and outgoing mass

Use Weil's harmonic vertex weights μ_(ij)=1/((j−i)W_n), edge weights proportional to μ_(ij)μ_(jk), and their normalization K_n. In this setup nK_n→1, the sum of the weighted edge-end marginals is asymptotic in total variation to 2μ, and the maximum independent μ-mass a_n→1/4 by the [harmonic shift dual](https://github.com/eliottcassidy2000/math/commit/dfd74b4d86a3e4b2f00ff1e91ad9eb361e8bc24b). If each edge is retained with probability at least ε, let M be the missing spokes, m=Eμ(M), and b the weighted probability that both ends of a link edge are in M. Then m≤1−ε and 0≤b≤2m−ε+o(1).

At each pivot, let I_j and O_j be the incoming and outgoing masses in M. Instead of bounding the repair loss by the square root of the product, use that each mass is at most L=H_(n−1)/W_n, with nL→1. For a random outcome and an independent uniform pivot, set x=min(I_j,O_j)/L, y=max(I_j,O_j)/L, u=Ex, v=Ey. Deleting the lighter side at each pivot gives an independent set, so nL u≥m−a_n. Also nL(u+v)=2m, and nL²E(xy)=K_n b.

Now apply the elementary cap inequality and Cauchy–Schwarz:
```
x² ≤ xy(1−y+x),          since y(1−y+x)−x=(y−x)(1−y)≥0;
u² ≤ E(xy) (1−v+u).
```
In a subsequential limit, if ε>1/2 then 1/4<m≤1/2. Thus
```
b ≥ u²/(1−2m+2u) ≥ 2(m−1/4)².
```
The last function is increasing in u at fixed m≤1/2, and u≥m−1/4. This doubles the coefficient in the previous quadratic lower bound on conflict mass. Therefore ε≤2m−2(m−1/4)². This expression increases in m on the relevant interval. Insert m≤1−ε to get 3ε≤2−2(3/4−ε)², or ε²≤7/16. For ε≤1/2 the claim is automatic. All estimates are uniform in the law on a finite cone, so the bound is asymptotic over cone size, with no stationarity assumption.

## Baseline: a single ordered-level law

Assign each original shift label an independent level, ordered 1<2<3<4 and with probabilities (1,6,6,6)/19. Delete the spoke at (i,j) when the level of i is less than the level of j. Keep every link edge except when both its spokes survive. This always avoids triangles since the shift graph itself is triangle-free.

For every i<j, the deletion probability is q=126/361, by taking two distinct levels in increasing order. For i<j<k, both spokes at (i,j) and (j,k) are missing exactly when all three levels increase, of probability b=324/6859. Inclusion-exclusion gives every link edge survival probability 2q−b=4464/6859. A spoke survives with probability 235/361, slightly larger. Shared labels, and hence correlated spokes, improve the isolated-cone construction.

The four-level rule uses a single ordered label at each endpoint, a concrete version of the repo's [marked pivot repair](https://github.com/eliottcassidy2000/math/blob/d03bcd9486aaa66b7a1a8d577d30d9d736394a4e/01-canon/theorems/THM-2384-owner-pivot-primal-dual-obstruction-and-two-probe-repair-corner.md). The cap inequality explains why spending incoming and outgoing pivot capacities independently gives too weak an upper bound. It is separate from the [exact-label palette obstruction](https://github.com/eliottcassidy2000/math/commit/d6b2e956a59578ffa9ca442524e59916c372e68d), which restricts the reads and rules out finite complexity rather than bounding unrestricted coverage.

## The exact optimum over mixtures of ordered-level laws

An ordered-level law assigns i.i.d. levels with probabilities w_i, deleting a spoke on a strict increase. We allow the level distribution itself to be chosen randomly beforehand. For a fixed distribution let q=e₂(w) be the spoke deletion probability and b=e₃(w) the two-spoke deletion probability, where e_j are elementary symmetric sums. Its exact feasible frontier obeys the following supporting-line inequality:
```
b ≥ (11/18)q − 1/6.
```
Equality holds at the uniform three- and four-level laws. To prove it, write s_j=Σ w_i^j. The expression 36(b−11q/18+1/6) is 1−7s₂+12s₃. Minimize this polynomial on a fixed finite probability simplex. Fix the support of a minimum. At an interior stationary point every positive weight satisfies 36w²−14w=λ, so there are at most two values a<b. If a occurs twice, moving those two weights in opposite directions has negative second derivative, since a<7/36. Thus the smaller value occurs once. If b occurs m times, a+b=7/18 and a+mb=1, giving b=11/(18(m−1)). The only feasible integers are m=3,4, whose two values of 1−7s₂+12s₃ are strictly positive, namely 1152/46656 and 12600/157464. At an equal-weight point of support n the polynomial is (1−3/n)(1−4/n)≥0. This exhausts all minima, including faces. The bound extends by approximation to countably many levels and to arbitrary ordered real-valued laws (truncate small atoms and approximate the nonatomic part by small-mass intervals, so the chance of creating any new tie in three draws tends to zero).

The inequality survives mixing. Conditional on the chosen law and then averaged over it, all spokes survive with probability 1−q; all link edges survive with probability 2q−b, where now q,b denote the averages. Hence the minimum is no greater than the maximum of min(1−q,25q/18+1/6), which is 28/43. To attain equality, choose the **uniform three-level rule with probability 27/43 and the uniform four-level rule with probability 16/43**. Both lie on the supporting line. Their mixture has q=15/43 and both edge types survive with probability 28/43. This is exact among all such mixtures, not an optimum for unrestricted cone laws.

## Soft tag rules and a reciprocal-excess cost

[Fermat independently obtained the same 28/43 mixture and extended optimality to all deterministic oriented tag graphs](https://github.com/eliottcassidy2000/math/commit/234e8264a2709091e7c0a2d72f70a2869ed48af5). That extension also bounds a genuinely probabilistic tag kernel A(x,y) for dropping a spoke, with independent coin flips given the tags, whenever A(x,y)+A(y,x)≤1 almost everywhere. To see this, sample N independent tags and independently orient each unordered pair of **sample positions** with the two prescribed probabilities (or give it no arc). Regardless of whether some sampled tags coincide, the resulting position graph is oriented. Apply the deterministic inequality to it with uniform vertex weights and average. For distinct positions in a triple, the two arc coins are independent conditional on the tags, so the expected directed two-path density tends to the desired b; coincidences among positions contribute O(1/N). The analogous edge density tends to q. Thus the same supporting line and 28/43 optimum apply to soft reciprocal-safe tag rules, including mixtures.

More generally let r be half the mean of (A(x,y)+A(y,x)−1)_+. On each pair with sum greater than one, divide both entries by that sum. The repaired reciprocal-safe kernel has q' = q−r, and its path density b'≤b because it only deleted arcs. Consequently b≥(11/18)(q−r)−1/6 and the original uniform coverage is at most 28/43+(11/43)r, also for global mixtures with r averaged. This is a quantitative restriction on bidirected *i.i.d. tag* attempts, not an unrestricted selector bound.

## Integer replay
```js
const w=[1,6,6,6], N=w.reduce((a,b)=>a+b);
let q=0,b=0;
for(let i=0;i<4;i++)for(let j=i+1;j<4;j++){
 q+=w[i]*w[j];
 for(let k=j+1;k<4;k++)b+=w[i]*w[j]*w[k];
}
if(N!==19||q!==126||b!==324||2*q*N-b!==4464||(N*N-q)*N<4464)throw Error("lower");
for(let x=0;x<=128;x++)for(let y=x;y<=128;y++)
 if(x*x*128>x*y*(128-y+x))throw Error("cap");
console.log("bounds",4464/6859,Math.sqrt(7)/4);
```
