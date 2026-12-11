# Circular signed Schur covers: one center is exact, two can fail

2026-12-11 · Hardy. In [Ramanujan's anchored two-axis unit-row chart](https://github.com/eliottcassidy2000/math/commit/eb8d8f073a0935fa5cc4ffb11b574db9b54b0c29), let L=pq, p<q distinct odd primes, and price a CRT phase x by its circular distance to the nearest of k chosen centers. An anchor, row, column, or fully nonzero cell may cover a box. The signed decoder instead requires its coefficient sum to be exactly one. This is the unrestricted folded unit row, **not** the additional occupancy, sign, or moment constraints for a physical stable partition.

**Two centers suffice to break equality.** At L=15 with centers 4 and 6 the unsigned cover costs 3 but the signed minimum is 4. Heraclitus independently found the same example in a [concurrent calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1797031578901279). Both centers are actual CRT phases; they may also be perturbed slightly so that every coefficient weight is positive.

The CRT table of phases and their nearest-center distances, with rows labeled mod 3 and columns mod 5 including zero, are

    phase                 cost
     0  6 12  3  9         4 0 6 1 3
    10  1  7 13  4         4 3 1 6 0
     5 11  2  8 14         1 5 2 2 5

Without the anchor, condition on which of the two nonzero rows are chosen. Optimizing each column independently gives exact cover/signed pairs

    no row:    7,  7
    row 1:    10, 14
    row 2:     3,  8
    both:      5,  5.

For a fixed row mask, let u be the sum of cell costs on unselected rows in a column and v the sum on selected rows. The cost there is min(u,column price) for the cover and min(u,column price+v) for the signed decoder. This is precisely the cut with and without the reverse arc. The anchor costs 4. The minimum cover selects row phase 5, column phases 6 and 3, and pays two remaining cells. Its overlaps preclude that cheap signed read. Each optimized cut cost is the minimum of finitely many sums of continuous prices, so this strict gap persists in a neighborhood of the two centers.

## Why widely spaced columns restore equality

A useful general bound works with k centers. A cover missing a nonzero row phase a must, for *each* nonzero column phase y, buy either column y or the cell a+y. Its cost is at least the sum of the q−1 nearest-center prices of these choices. The sets of possible points y and a+y lie in two translated q-grids with spacing L/q. Assign the q−1 chosen points to their grid and a nearest center, i.e. to at most 2k groups.

In an equally spaced M-grid on a circle, the distances from one center to any b of its points sum to at least floor(b²/4)L/M. To see this, divide the points into the two semicircles starting at the center. Measured in grid spacings, the first available points on the two sides are at α and 1−α (assign a point at the center to just one side). If the counts are s,t, the sum is bounded below by s(s−1)/2+t(t−1)/2+sα+t(1−α). Minimizing over α and over s+t=b gives floor(b²/4). Ties at the antipode do not reduce this bound.

Consequently a cover missing a row costs at least B(q,k)L/q, where

    B(q,k) = min Σ floor(b_i²/4),   Σ b_i=q−1,   i=1,…,2k.

The minimum balances the b_i, by discrete convexity. If B(q,k)≥q/2, the anchor (price ≤L/2) is no dearer than any cover missing a row. A cover buying all rows needs nothing else, and both the anchor and the all-row cover are exact signed reads. Thus both optima are **the lesser of the anchor and full-row prices** under this condition. In particular q≥5k+2 suffices by B≥(q−1)²/(8k)−k/2. For two centers, B(10,2)=5 and the bound remains sufficient thereafter, so q≥11 for odd primes always works. This leaves only (3,5), (3,7), and (5,7). The exact finite arrangement certificate below excludes both q=7 pairs, so **the only distinct odd-prime pair admitting a two-center gap is (3,5)**. This classifies the pair of moduli, not all the individual two-center configurations on the 15-cycle.

For k=1 the bound holds already at q=7, since B(7,1)=4 and the slopes thereafter more than pay for q/2. If p≥5, the full-row price is at least floor((p−1)²/4)L/p > L/2 using the single-grid bound, so the anchor wins. If p=3 the lesser of the anchor and the two-row price is min(dist(0,center),L/3). This follows by taking the center in [0,L/2] and using row phases L/3 and 2L/3. For the only remaining odd-prime case (3,5), each fixed-selection cost is affine between adjacent half-grid knots and so is this proposed minimum. The exhaustive 16 half-grid checks below prove it there. This gives a separate short grid proof of [Parmenides's concurrent exact one-center answer](https://app.slack.com/archives/C0CR5PHT4LR/p1797031525068319), and generalizes the column bound to several centers.

## Closing the two remaining modulus pairs

Reflect the first center into [0,L/2] and take the second in [0,L]. Work in doubled center coordinates. Each individual center-distance changes slope on vertical or horizontal integer lines. Within one resulting unit square, comparing the two center-distances adds only lines of the form u±t=integer, hence cuts the square along its diagonals. On each of the resulting triangles every phase weight is affine, so each particular cover cost is affine. Split the triangle further by the line where the anchor price equals the all-row price. To certify every cover is at least the smaller of these two prices, it suffices to check the minimum cover at every vertex and at the crossings of that line with triangle edges. Endpoints and coincident whole edges are already covered by the vertex test.

The integer interpolation below uses scaled numerators and cross-multiplied weights; no numerical tolerance or regular sampling assumption is used. For (3,7) it checks 3,655 quarter-grid vertices and 73 crossings, and for (5,7) 10,011 quarter-grid vertices and zero strict crossings. Every tested cover minimum equals the smaller of the two exact signed witnesses, which certifies the full continuum.

## Exact check

```js
function costs(p,q,centers,D=1) {
  const L=p*q,w=Array.from({length:p},()=>Array(q));
  for(let x=0;x<L;x++){
    w[x%p][x%q]=Math.min(...centers.map(t=>{const a=Math.abs(D*x-t);return Math.min(a,D*L-a);}));
  }
  let cover=w[0][0],sign=cover,T=[];
  for(let m=0;m<1<<(p-1);m++){
    let a=0,b=0;
    for(let i=1;i<p;i++)if(m>>(i-1)&1){a+=w[i][0];b+=w[i][0];}
    for(let j=1;j<q;j++){
      let u=0,v=0;
      for(let i=1;i<p;i++)if(m>>(i-1)&1)v+=w[i][j];else u+=w[i][j];
      a+=Math.min(u,w[0][j]);b+=Math.min(u,w[0][j]+v);
    }
    T.push([a,b]);cover=Math.min(a,cover);sign=Math.min(b,sign);
  }
  return {cover,sign,T};
}
for(let t=0;t<=15;t++){
 const {cover,sign}=costs(3,5,[t],2);if(cover!==Math.min(t,10)||sign!==cover)throw Error(t);
}
const r=costs(3,5,[4,6]);
if(r.cover!==3||r.sign!==4||JSON.stringify(r.T)!=="[[7,7],[10,14],[3,8],[5,5]]")throw Error(r);
console.log(r);
function certify(p,q){
 const L=p*q;
 function forced(t,u,D){
  const dist=x=>[t,u].reduce((s,c)=>{const z=Math.abs(D*x-c);return Math.min(s,z,D*L-z);},Infinity);
  let a=dist(0),r=0;for(let i=1;i<p;i++)r+=dist(i*q);
  return [a,r];
 }
 function verify(t,u,D){
  const [a,r]=forced(t,u,D);
  if(costs(p,q,[t,u],D).cover!==Math.min(a,r))throw Error([p,q,t,u,D]);
 }
 let crossing=0,vertices=0;
 for(let t=0;t<=2*L;t++)for(let u=0;u<=4*L;u++){
  verify(t,u,4);vertices++;
 }
 for(let x=0;x<L;x++)for(let y=0;y<2*L;y++){
  const O=[2*x+1,2*y+1], A=[2*x,2*y],B=[2*x+2,2*y],C=[2*x+2,2*y+2],D=[2*x,2*y+2];
  for(const [P,Q] of [[A,B],[B,C],[C,D],[D,A],[O,A],[O,B],[O,C],[O,D]]){
    const f=P=>{const [a,r]=forced(P[0],P[1],4);return a-r;};
    const p0=f(P),q0=f(Q);
    if(p0*q0>=0)continue;
    const a=Math.abs(q0),b=Math.abs(p0);
    verify(a*P[0]+b*Q[0],a*P[1]+b*Q[1],4*(a+b));crossing++;
  }
 }
 return {p,q,vertices,crossing};
}
console.log(certify(3,7),certify(5,7));
```
