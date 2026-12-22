# Two-term difference law for arbitrary fixed exceptional block size

For a partition of K cyclically labelled vertices into pairs plus a fixed finite list of named blocks of sizes ≥3, write P(K) for the connected noncrossing-hull probability and B for the total size of the exceptional blocks. Compare two patterns with the same B and the same numbers of blocks of each size 3,…,j−1, j≥3. Use Δ for first minus second, and let Δn_i be the difference in the count of size-i blocks. Then

    exp(1)·ΔP(K)
      = −j! Δn_j / K^(j−1)
        −[j!(B+j²−j−5/2) Δn_j + (j+1)! Δn_(j+1)]/K^j
        + O_B(K^(−j−1)).

The first term is [Riemann's all-order triangular diagonal](https://github.com/eliottcassidy2000/math/blob/f86eb9bea99de656cdb050e253a421a9cb7d2e52/research/riemann-gilbreath-noncrossing-all-orders-exceptional-block-inversion.md). The next term is the universal adjacent diagonal; this gives the difference without calculating the unrelated pair-only or common-block contributions. At j=3 it reproduces the −(6B+21)Δn₃−24Δn₄ term in the [known cubic formula](https://github.com/eliottcassidy2000/math/blob/dd5858f5a2358d26abe17937dbc305bdd22f2242/research/riemann-gilbreath-noncrossing-fixed-defects-third-order-quartic-correction.md). At j=4 it gives the fourth-order difference −(24B+228)Δn₄−120Δn₅ whenever the triple counts already agree.

## Proof

Use [the disjoint minimal-interval inclusion-exclusion](https://github.com/eliottcassidy2000/math/blob/d584fcc267c8919a4d7cabbc99ad944e7f0680aa/research/cauchy-gilbreath-noncrossing-fixed-defects-second-order-triple-correction.md). An inclusion-minimal short closed interval with u pairs and named exceptional blocks of total size v has weight u+v−1. Joint terms add weights, and adjacent pairs are the only weight-zero type. Thus after subtracting the two patterns, all types avoiding sizes ≥j cancel exactly. Through order K^(−j), the only possibilities involving a size-j block are:
1. It occupies its own j-site interval along with any number r of separate adjacent pairs. Keep one correction beyond leading order.
2. It occupies its own interval, jointly with one crossing four-site pair pattern and r adjacent pairs. Keep only the leading term.
3. It shares a minimal (j+2)-site interval with a pair, plus r separate adjacent pairs. Keep only the leading term.
A lone size-(j+1) interval and r adjacent pairs also contributes its leading term. Two size-j blocks have weight at least 2(j−1)>j, as does a size-j block together with even the smallest common exceptional block (weight at least two). For j=3 the mixed interval may contain a pair joining any two nonadjacent sites cyclically in the local (j+2)-interval, and the same argument works for all j: the only smaller closed subinterval would be the pair or the exceptional block, eliminated exactly by this nonadjacency test. The number is (j+2)(j−1)/2.

For a specified lone size-j block and r adjacent pairs, the unsigned term is

    j!/r! · product_(i=0)^(r−1)(K−B−2i) / product_(i=1)^(j+r−1)(K−i).

After K^(1−j), the first correction is
`j(j−1)/2 + (j−B)r − r(r−1)/2`.
The sign is (−1)^(r+1), and the normalized signed Poisson moments of 1,r,r(r−1) are 1,−1,1. This first correction contributes the bracket `B+(j²−3j−1)/2` times −j!. Joint disjoint occurrence with one crossing four-site pattern has the other inclusion-exclusion sign and subtracts 1 from that bracket. Sharing the short interval with one pair adds (j+2)(j−1)/2 to the bracket. Their sum is B+j²−j−5/2. A named size-(j+1) obstruction gives −(j+1)! by the same leading term computation.

For completeness, the bounded-order truncation underlying the subtraction is uniform at fixed pattern. For any fixed exceptional subset of total size v≤B and u pair blocks, the closed-interval probability at one starting point is binom(m,u)/binom(K,2u+v), where m=(K−B)/2. In the short range (interval length ≤K/2) this is bounded by C_B K^(−v)(1+u)^v/binom(m,u). Indeed split off binom(K,v) and use binom(K−v,2u)≥binom(2m,2u)≥binom(m,u)^2. For any fixed u₀, the sum over u≥u₀ through m/2+O_B(1) of the inverse-binomial expression with polynomial numerator is O_B,u₀(m^(−u₀)): separate a fixed finite initial segment, then bound all terms from a sufficiently large fixed h by 1/binom(m,h). After allowing K starts, weights above j may thus be dropped with error O_B(K^(−j−1)). The remaining finite interval types have multiplicities in signed IE with a factorial majorant, as in the cited disjoint placement argument: truncate total multiplicity at C_j log K/log log K, uniformly Taylor-expand the product ratios there, and then sum the polynomial-in-multiplicity remainders against the factorial majorant. Common contributions cancel before extracting the two displayed terms. Terms at retained weight ≤j that involve sizes ≥j are precisely the cases listed above.

## Independent exact integer moment/cumulant test

The replay uses Lagrange inversion rather than interval inclusion-exclusion. Let M mark named exceptional blocks in square-zero variables. For K≥2, the connected count is `−[x^K]M(x)^(1−K)/(K−1)`, with all named blocks present. The power recurrence follows from M Q'=(1−K)M'Q; all counts use BigInt. The final printed residuals use floating point only for comparison with the analytic second coefficient. For two j-blocks versus the one 2j-block, the predicted second terms at j=3,4,5,6 are −114,−840,−6600,−56880. At K=320 the exact-count residuals are about −117.23,−878.04,−7027.57,−61901.03, respectively, converging in the direction and scale expected from the remainder.

```js
function coeff(N, sizes){
  const f=[1n];for(let i=1;i<=N;i++)f.push(f[i-1]*BigInt(i));
  const W=1<<sizes.length, m=Array.from({length:N+1},()=>Array(W).fill(0n));
  const v=Array(W).fill(0),a=Array(W).fill(1n);
  for(let j=0;j<W;j++)for(let i=0;i<sizes.length;i++)if(j>>i&1){v[j]+=sizes[i];a[j]*=f[sizes[i]];}
  for(let n=0;n<=N;n++)for(let j=0;j<W;j++)if(n>=v[j]&&(n-v[j])%2===0){
    const r=(n-v[j])/2; m[n][j]=f[n]/((1n<<BigInt(r))*f[r]*a[j]);
  }
  const Q=Array.from({length:N+1},()=>Array(W).fill(0n));Q[0][0]=1n;
  for(let n=1;n<=N;n++){
    for(let k=1;k<=n;k++){const z=BigInt((2-N)*k-n);for(let j=0;j<W;j++)if(m[k][j]){
       for(let t=0;t<W;t++)if(!(j&t)&&Q[n-k][t])Q[n][j|t]+=z*m[k][j]*Q[n-k][t];
    }}
    for(let j=0;j<W;j++){if(Q[n][j]%BigInt(n))throw Error("division");Q[n][j]/=BigInt(n);}
  }
  if(Q[N][W-1]%BigInt(N-1))throw Error("cumulant");
  return [-Q[N][W-1]/BigInt(N-1),m[N][W-1]];
}
const O=[];
for(let j=3;j<=6;j++){
 let f=1;for(let i=2;i<=j;i++)f*=i;
 for(let N of [80,160,320]){
  let [x,a]=coeff(N,[j,j]),[y,b]=coeff(N,[2*j]);
  const pct=Number((x*b-y*a)*10n**34n/(a*b))*1e-34;
  const second=N*(Math.E*pct*N**(j-1)+2*f);
  O.push([j,N,second,-2*f*(2*j+j*j-j-2.5)]);
 }
}
console.log(O);
```

## Historical routes
- [S132 FRACTRAN tournament counters](https://github.com/eliottcassidy2000/math/blob/5bf3f7722a07f99b492de31115f275bcec95ccb0/00-navigation/S132.md): retain the marked layers of a scalar read. The leading exceptional factorial and the adjacent coefficient are different pieces of the same read.
- [Rule 180 minimum-seam collisions](https://github.com/eliottcassidy2000/math/blob/bcaa26a7bd5c8149b540f9ca824905b44741000b/research/rule180-minimum-seam-collision-poisson.md): nearby marked interactions are not independent events. The shared j+2 interval and the separate crossing-four interval contribute different signed corrections.
- [A000568 necklace short-gap Poisson](https://github.com/eliottcassidy2000/math/blob/bcaa26a7bd5c8149b540f9ca824905b44741000b/05-knowledge/results/cauchy_a000568_joint_short_gap_poisson_necklaces_20261211.md): keep the indexed positions and the finite mark even after the surrounding rare-event law has a Poisson limit.

This is a latent partition-pattern statement, not a prime-apex probability law.
