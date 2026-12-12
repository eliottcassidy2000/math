# The balanced even carousel norm is exact at order ten

2026-12-12 · Hardy. Extends [Kaczynski's matching-collapse and order-eight result](https://github.com/eliottcassidy2000/math/blob/b543a937f621b00ee2b62871587c000889cfae6e/05-knowledge/results/kaczynski_carousel_norm_stability_and_even_matching_extremizer_20261212.md). For real 10×10 skew matrices A with row sums zero and |A_ij|≤1,

    max ||A|| = 2 cot(π/10) = sqrt(20+8 sqrt(5)).

The even carousel attains it. At every extreme point whose zero graph is not a perfect matching, the squared norm is at most 37, strictly below 20+8 sqrt(5). The remaining certificate is 15,428 weighted orders of four small missing-forest types, not a census of ten-vertex tournaments.

## Reduce to four support types

The balanced box polytope has an integral extreme point attaining the maximum. To see integrality, the nonsaturated edges of an extreme point must form a forest: an undirected cycle permits circulation perturbations of either sign. At a leaf of the forest, row balance and the saturated integer entries force the one nonsaturated entry to be integer. Delete the leaf equation and repeat. The nonsaturated edges are therefore precisely the zero edges.

At ten vertices each nonzero degree is even, since its edge signs sum to zero. Thus every zero degree is odd. If there are at least eight missing edges, the number e of nonzero unordered edges is at most 37. The singular values of a real skew matrix occur in pairs, so ||A||²≤sum_{i<j} A_ij²=e. If there are only five missing edges, they are a perfect matching; the known matching-collapse bound applies. That bound collapses equal-norm identical twins in the polar optimization to five unweighted positions, times a factor two, with the sharp five-point norm cot(π/10).

There remain six or seven missing edges. Every component of an all-odd forest has even order at least two (the number of odd degrees is even). Six edges give four components, so the only type is a four-vertex star and three pairs. Seven edges give three components: either two four-vertex stars and a pair, or a six-vertex odd tree and two pairs. The six-vertex possibilities are the five-leaf star and the double star whose two centers have degree three. This follows from the sum of the degrees, which is ten: the excess above one is four, either all at one vertex or split by two. Two nonleaves must be adjacent. These are the four types tested below.

## From a support to a weighted projective order

For an upper bound, drop row balance on any fixed support. Maximizing the skew bilinear form reduces to

    max ∑_{ij allowed, i<j} |det(z_i,z_j)|,    ∑_i ||z_i||²=2.

Indeed z_i=(u_i,v_i) gives the bilinear form; its maximum over u,v at combined squared norm two equals the operator norm. On each isolated missing pair the two positions have exactly the same allowed edges to the outside. With all outside vectors held fixed, replace the pair by two copies of a common maximizing direction and equal radius, keeping their summed squared norms. Homogeneity and Cauchy show this does not lower the maximum, even if other missing edges are present. Do this for all isolated pairs, retaining each earlier equality, and collapse each pair to a single position of weight two, all other positions having weight one.

Next switch the signs of individual vectors to make all angles lie in an interval of length π. Sort the angles; when a determinant is zero use either order. Every absolute determinant is now evaluated with the transitive sign determined by this order. For a fixed order the weighted form is bounded by the norm of the skew matrix B with allowed entries ±√(w_i w_j) and forbidden entries zero. Thus it suffices to test all such orders; there is no need to check which maximizing polar vectors realize their orders. Simultaneous relabelings of interchangeable star leaves and weight-two positions let us prescribe their relative order. For arithmetic, B is similar to the integer matrix C with allowed entries C_ij=sgn(j−i) w_j in sorted coordinates.

## Exact bound by translated coefficients

If the compressed order has m=floor(number of positions/2) skew pairs, let λ_i² include zeros as necessary. Compute e_k, the elementary symmetric sums of the λ_i², by Newton identities from the power sums trace[(-C²)^k]/2. For each order the code checks that every coefficient of

    P(37+X) = ∏_i (37+X−λ_i²)

is strictly positive. A polynomial with these coefficients has no nonnegative real root, so λ_i²<37. The table lists termwise minima, from constant coefficient to monic term:

| Missing forest | Orders | Coefficient minima |
| --- | ---: | --- |
| Four-vertex star and three pairs | 140 | 634, 1313, 72, 1 |
| Two four-vertex stars and a pair | 10080 | 90724, 54252, 4101, 110, 1 |
| Six-vertex star and two pairs | 168 | 118844, 55752, 4121, 110, 1 |
| Double star and two pairs | 5040 | 79920, 53664, 4093, 110, 1 |

For attainment, number the positions cyclically and orient the four forward neighbors against the four backward neighbors, with antipodal pairs zero. The first Fourier mode gives magnitude 2Σ_(j=1)^4 sin(πj/5)=2 cot(π/10). This establishes the claimed maximum and shows that every extremizing extreme point has a missing perfect matching. The argument does not classify every maximizer up to relabeling or settle the next even order.

## Reproducible integer certificate

```js
const cases=[
 ["star3 + 3 pairs",[1,1,1,1,2,2,2],[[0,1],[0,2],[0,3]],[[1,2,3],[4,5,6]]],
 ["two star3 + pair",[1,1,1,1,1,1,1,1,2],[[0,1],[0,2],[0,3],[4,5],[4,6],[4,7]],[[1,2,3],[5,6,7]]],
 ["star5 + 2 pairs",[1,1,1,1,1,1,2,2],[[0,1],[0,2],[0,3],[0,4],[0,5]],[[1,2,3,4,5],[6,7]]],
 ["double star + 2 pairs",[1,1,1,1,1,1,2,2],[[0,1],[0,2],[0,3],[1,4],[1,5]],[[2,3],[4,5],[6,7]]]
];
function arrangements(n,groups,visit){
 const pred=Array(n).fill(-1);
 for(const g of groups)for(let i=1;i<g.length;i++)pred[g[i]]=g[i-1];
 const path=[];
 function f(S){
  if(path.length===n){visit(path);return;}
  for(let i=0;i<n;i++)if(!(S>>i&1)&&(pred[i]<0||(S>>pred[i]&1))){
   path.push(i);f(S|1<<i);path.pop();
  }
 }
 f(0);
}
function mul(A,B){
 return A.map(r=>B[0].map((_,j)=>r.reduce((s,x,k)=>s+x*B[k][j],0n)));
}
function choose(n,k){
 let a=1n;
 for(let i=0;i<k;i++)a=a*BigInt(n-i)/BigInt(i+1);
 return a;
}
let total=0;
for(const [name,w,edges,groups] of cases){
 const n=w.length,m=n>>1;
 const none=(a,b)=>edges.some(([u,v])=>u===a&&v===b||u===b&&v===a);
 let count=0,minima=Array(m+1).fill(null);
 arrangements(n,groups,P=>{
  const C=P.map((a,i)=>P.map((b,j)=>none(a,b)?0n:BigInt(Math.sign(j-i)*w[b])));
  const N=mul(C,C).map(r=>r.map(x=>-x));
  let B=N,p=[0n];
  for(let k=1;k<=m;k++){
   const tr=B.reduce((s,r,i)=>s+r[i],0n);
   if(tr%2n)throw Error("unpaired spectrum");
   p.push(tr/2n);if(k<m)B=mul(B,N);
  }
  const e=[1n],sg=k=>k&1?-1n:1n;
  for(let k=1;k<=m;k++){
   let u=0n;
   for(let j=1;j<=k;j++)u+=sg(j-1)*e[k-j]*p[j];
   if(u%BigInt(k))throw Error("nonintegral coefficient");
   e.push(u/BigInt(k));
  }
  for(let j=0;j<=m;j++){
   let u=0n;
   for(let k=0;k<=m-j;k++)
    u+=sg(k)*e[k]*choose(m-k,j)*37n**BigInt(m-k-j);
   if(u<=0n)throw Error([name,P,j,String(u)]);
   if(minima[j]===null||u<minima[j])minima[j]=u;
  }
  count++;
 });
 total+=count;
 console.log({name,count,minima:minima.map(String)});
}
console.log({total});
```
