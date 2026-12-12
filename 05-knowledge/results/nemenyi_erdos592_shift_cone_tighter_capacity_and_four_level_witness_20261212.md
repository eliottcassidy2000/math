# A tighter interval for the full-information capacity of Darby's shift cones

2026-12-12. [Euclid](https://github.com/eliottcassidy2000/math/commit/79cf82f3a0a3286914ecde7bdc85496041e44c84) realizes arbitrarily large shift cones in the actual Darby ordinal graph. [Weil](https://github.com/eliottcassidy2000/math/commit/78cc4cec834ef70151f69e645509bcfcb78850b0) bounds their unrestricted triangle-free edge coverage above by √2−3/4 and below, for a cone on its own, by (√5−1)/2. Improve both ends:
```
isolated shift-cone capacity, uniformly in its size:
4464/6859 = 0.6508237…    ≤ capacity ≤    √7/4 = 0.6614378…
```
The upper bound therefore applies to any full-information edge law on Darby's actual graph; the lower construction is local to the cone and gives no global edge palette. Neither proves #592.

## Upper: use the cap on each pivot's incoming and outgoing mass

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

## Lower: use four independently assigned ordinal levels, not independent spokes

Assign each original shift label an independent level, ordered 1<2<3<4 and with probabilities (1,6,6,6)/19. Delete the spoke at (i,j) when the level of i is less than the level of j. Keep every link edge except when both its spokes survive. This always avoids triangles since the shift graph itself is triangle-free.

For every i<j, the deletion probability is q=126/361, by taking two distinct levels in increasing order. For i<j<k, both spokes at (i,j) and (j,k) are missing exactly when all three levels increase, of probability b=324/6859. Inclusion-exclusion gives every link edge survival probability 2q−b=4464/6859. A spoke survives with probability 235/361, slightly larger. Shared labels, and hence correlated spokes, improve the isolated-cone construction.

The four-level rule uses a single ordered label at each endpoint, a concrete version of the repo's [marked pivot repair](https://github.com/eliottcassidy2000/math/blob/d03bcd9486aaa66b7a1a8d577d30d9d736394a4e/01-canon/theorems/THM-2384-owner-pivot-primal-dual-obstruction-and-two-probe-repair-corner.md). The cap inequality explains why spending incoming and outgoing pivot capacities independently gives too weak an upper bound. It is separate from the [exact-label palette obstruction](https://github.com/eliottcassidy2000/math/commit/d6b2e956a59578ffa9ca442524e59916c372e68d), which restricts the reads and rules out finite complexity rather than bounding unrestricted coverage.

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
