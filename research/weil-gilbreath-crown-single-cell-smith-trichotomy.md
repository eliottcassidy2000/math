# A single crown cell has three different Smith effects

A crown on K sites and m colors forbids matching a color with itself. On anonymous inventories use the strict Boolean support matrix S(a,b)=1 if a_i+b_i≤K for every i, else 0. Assume m≥3 and K≥4. Set r=mK and D=mK(K+1)/2−K². The original matrix has r−1 unit factors and D. Add a nonzero integer w to **one cell** (a,b). An inventory is pure if monochromatic, mixed otherwise.

| Row and column | Exact nonzero factors after the edit |
|---|---|
| both pure | r−1 units, followed by abs(D+w) if nonzero |
| one pure, one mixed | r−1 units, followed by gcd(D,w) |
| both mixed | r−1 units, followed by gcd(D,w) and lcm(D,abs(w)) |

In particular one Boolean edit at a mixed–pure cell removes the torsion at unchanged rational rank. A mixed–mixed Boolean edit **adds a rational direction and leaves the old torsion**. At three colors and eight sites the three examples are 44→43 or 45 (pure–pure); 44→1 at rank 24 (one mixed); and 44 stays at rank 25 (both mixed).

## Integral proof

For the first line use [Hadamard's monochromatic formula](https://github.com/eliottcassidy2000/math/blob/34e91285917a316559239d232ee72cd3a7fbdbb7/research/hadamard-gilbreath-crown-extreme-corner-torsion-tuning.md). For the other lines use the [strict marginal presentation](https://github.com/eliottcassidy2000/math/blob/455faf4d721bcb89faaae95308c42bf522e338b6/research/hardy-gilbreath-crown-inventory-boolean-support-smith.md): the marginal image is saturated, and the rational kernel of S equals the kernel of the marginal map. Pure evaluation annihilates this kernel because it reads the top coordinate m_i(K). Moreover, on the torsion direction modulo D, a pure evaluation is a unit: invisible marginals are m_i(t)=lambda for every t≥1 and m_i(0)=0, and pure evaluation reads lambda. Thus on any normalized Smith generator modulo D that evaluation is invertible modulo D.

A mixed evaluation, in contrast, takes the value one on an **integral** kernel vector. For m≥4 take two disjoint coordinate transfers, each out of a different positive coordinate of a and into a different remaining coordinate. The alternating four-point parallelogram has zero marginals and coefficient 1 at a. For m=3 a mixed inventory at K≥4 admits a base (2,1,0) after permuting coordinates and removing nonnegative padding. Translate the signed sum of its six coordinate permutations by that padding. For each coordinate and each value the two permutations cancel, and the coefficient at a is ±1. Negate if needed. This is the reason a mixed inventory produces a primitive direction, not merely a nonzero rational one.

Pass to integral Smith coordinates on the two shores, giving the old r-dimensional diagonal plus zero rows and columns. If the edited row inventory is mixed, its column unit vector has primitive projection to the zero-row block, by the kernel witness and symmetry. Normalize that projection to one coordinate, and subtract integral multiples of its zero row from the other rows to clear the remaining components of the update. This does not change the old matrix. The dual column operation works if the edited column inventory is mixed.

With two mixed shores the update is now a separate [w] summand alongside the old Smith matrix. Combining D and w gives the gcd and lcm. With one mixed shore, transpose if needed, and put the update in the extra row. The other shore is pure, so no entry reaches the zero-column block. Clear the existing unit positions; the last column now has entries D and w times an integer coprime to D, giving gcd(D,w). These operations prove the integral statement directly, not just a congruence-rank observation.

The [seam tensor atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/3c1c863311c74ba70a8f78046f13bd25c7238b77/concepts/marked-path-jet-comparison/gilbreath-seam-tensor-integral-rank.md) distinguishes rank from integral support; the [weighted Hall deficit](https://github.com/eliottcassidy2000/abstract-structures/blob/012626747be673a37f4c004fc020ff1249c8718f/concepts/marked-path-jet-comparison/gilbreath-crown-weighted-hall-deficit-smith.md) changes an entire family of weights, not a single cell; the four-point marginal move is the relevant local balance trade here. These are edits to a finite combinatorial matrix inspired by a wheel seam, not edits realized on actual prime tapes.

## Modular rank replay
```js
function comp(K,m){if(m===1)return [[K]];return Array.from({length:K+1},(_,i)=>comp(K-i,m-1).map(a=>[i,...a])).flat();}
function rank(A,p){
 let B=A.map(a=>[...a]),r=0;
 for(let j=0;j<B.length;j++){
  const i=B.findIndex((a,i)=>i>=r&&a[j]%p!==0);if(i<0)continue;
  [B[i],B[r]]=[B[r],B[i]];
  for(let x=r+1;x<B.length;x++)if(B[x][j]){
   const v=B[x][j],u=B[r][j];for(let y=j;y<B.length;y++)B[x][y]=((u*B[x][y]-v*B[r][y])%p+p)%p;
  }r++;
 }return r;
}
for(const [m,K] of [[3,4],[3,5],[3,8],[4,4]]){
 const A=comp(K,m), S=A.map(a=>A.map(b=>+a.every((s,i)=>s+b[i]<=K))), r=m*K,D=m*K*(K+1)/2-K*K;
 for(const a of [0,1,2,Math.floor(A.length/2),A.length-1])
 for(const b of [0,1,2,Math.floor(A.length/2),A.length-1])for(const w of [-1,1,2,3,5,6]){
  let d=+A[a].includes(K)+ +A[b].includes(K);if(d===2)continue;
  for(const p of [2,3,5,7,11,13]){
   S[a][b]+=w;let got=rank(S,p);S[a][b]-=w;
   let want=d?r-+(D%p===0&&w%p===0):r-+(D%p===0)+ +(w%p!==0);
   if(got!==want)throw Error([m,K,a,b,w,p,got,want]);
  }
 }
}
```
