# Perfect triangle-to-five-cycle prediction detects doubly regular switching classes
December 12, 2026 · Hardy

Fix an odd-order tournament on n≥5 vertices and switch it by an arbitrary vertex cut. Let C₃,C₅ be the directed simple cycle counts up to rotation, and μ₃,μ₅ their fair-tournament means. Then the following are equivalent:

1. Across all cuts, C₅ is an affine function of C₃.
2. The switching class contains a doubly regular tournament.
3. Across all cuts, C₅−μ₅ = ((n−2)(n−3)/4)(C₃−μ₃).

This is stronger than an asymptotic covariance comparison: no predictor error is allowed, and exact equality characterizes the class. It extends [Euclid's even-path expansion](https://github.com/eliottcassidy2000/math/commit/be87a611cf354aa528c4046b695beecb66daa0fb) and is compatible with the [sharp switching triangle-variance floor](https://github.com/eliottcassidy2000/math/commit/57ae9cfc9c5c5922d4672caf7569d4fda89bf0be).

## Two cycle counts read two matrix powers on the same Walsh bank

Write S for the skew sign matrix, B=S², and ε_i=±1 for the switching cut. Every path product changes by the sign at its two endpoints only. Therefore the signed wedge sum W and signed simple four-edge path sum P after switching are quadratic forms with no diagonal term:

    W(ε) = Σ_(i<j) B_ij ε_i ε_j,
    P(ε) = Σ_(i<j) [B² + 3(n−2)B]_ij ε_i ε_j.

The first identity sums the possible wedge centers. For the second, start from all walks of length four, coefficient (S⁴)_ij, and remove repeated vertices. In a walk (i,a,b,c,j) with i≠j, consecutive equalities contribute zero. The five possible other equalities are b=i,c=i,c=a,a=j,b=j. The single-event sum is −3(n−1)B_ij (the two odd return walks have zero diagonal). The double-event sum is −3B_ij: four terms are −B_ij and one is +B_ij, with all others zero; intersections of three events contribute zero. Inclusion–exclusion gives the displayed path coefficient.

By the even-path expansion,

    C₃−μ₃ = W/4,
    C₅−μ₅ = binom(n−3,2) W/8 + P/16.

Each product ε_i ε_j has zero mean under a uniform cut, so μ₃,μ₅ really are also the means within the fixed switching class. Distinct endpoint monomials are orthogonal; hence an affine relation is equivalent to (B²)_ij = a B_ij for some real a and all i≠j. For any S with B off-diagonal nonzero, the optimal linear regression residual variance is 1/256 times the squared Euclidean distance from the off-diagonal list of B² (one entry per unordered pair) to the span of the corresponding list of B.

## Rigidity of the matrix condition in odd order

If B²−aB is diagonal, that diagonal commutes with B. Since n is odd, each off-diagonal B_ij is the sum of an odd number n−2 of signs, so it is nonzero. The diagonal is therefore scalar. Real skew matrices in odd order have a kernel, which forces the scalar to be zero. Reducing S mod 2 gives the matrix with zero diagonal and ones elsewhere, of rank n−1 in odd order. Thus S and B have real rank exactly n−1.

The equation B²=aB now says that every nonzero eigenvalue of B is the same; its trace gives a=−n. Therefore B=−nI+nwwᵀ for a real unit kernel vector w. Its diagonal is −(n−1), so every |w_i| equals 1/√n. Switching those signs gives a matrix S' with S'1=0 and (S')²=J−nI. A regular tournament with this equation is doubly regular: the off-diagonal row dot products are all −1, which together with equal outdegrees gives (n−3)/4 common outneighbors for every pair. Conversely those same row identities hold in a doubly regular tournament.

In that gauge B_ij=1 and (B²)_ij=−n off the diagonal, so P=(2n−6)W and the stated slope follows. In particular in a doubly regular class, under a uniform cut W=((Σε_i)²−n)/2. Thus along any sequence of such tournaments, 8(C₃−μ₃)/n tends to Z²−1 for standard normal Z, and the five-cycle fluctuation is exactly proportional already at finite n. This differs from the independent-edge tournament law and does not address Chan–Pak attainability.

## Replay

The path identity is checked at 13,679 endpoint pairs, including every labeled order-five tournament. Literal cycle enumeration checks the slope on all 128 cut vectors of the order-seven Paley tournament and 64 draws each at orders 11 and 19.

```js
const mul=(A,B)=>A.map(a=>a.map((_,j)=>a.reduce((s,x,i)=>s+x*B[i][j],0)));
let pathChecks=0, small=0, switched=0;
function test(S) {
 const n=S.length,B=mul(S,S),D=mul(B,B),pairs=[];
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
  let v=0;
  for(let a=0;a<n;a++)if(a!==i&&a!==j)for(let b=0;b<n;b++)if(b!==i&&b!==j&&b!==a)
   for(let c=0;c<n;c++)if(c!==i&&c!==j&&c!==a&&c!==b)v+=S[i][a]*S[a][b]*S[b][c]*S[c][j];
  if(v!==D[i][j]+3*(n-2)*B[i][j])throw Error("path matrix");pathChecks++;
  pairs.push([B[i][j],D[i][j]]);
 }
 if(n%2){
  const [a,b]=pairs[0], perfect=pairs.every(([x,y])=>a*y===b*x);
  const drt=pairs.every(([x])=>x===1||x===-1)&&B.slice(1).every((R,i)=>R.slice(i+2).every((x,j)=>x===B[0][i+1]*B[0][j+i+2]));
  if(perfect!==drt)throw Error("rigidity");
 }
}
for(let b=0;b<1024;b++){
 const A=Array.from({length:5},()=>Array(5).fill(0));let k=0;
 for(let i=0;i<5;i++)for(let j=i+1;j<5;j++){A[i][j]=(b>>k++&1)?1:-1;A[j][i]=-A[i][j];}
 test(A);small++;
}
let seed=29;
for(let n=6;n<=12;n++)for(let t=0;t<12;t++){
 const A=Array.from({length:n},()=>Array(n).fill(0));
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){seed=(1664525*seed+1013904223)>>>0;A[i][j]=(seed>>>31)?1:-1;A[j][i]=-A[i][j];}
 test(A);
}
function cycle(S,k){
 const n=S.length;let total=0;
 function go(a,z,bits,len){if(len===k){total+=Number(S[z][a]===1);return;}
  for(let j=a+1;j<n;j++)if(!(bits>>j&1)&&S[z][j]===1)go(a,j,bits|1<<j,len+1);}
 for(let i=0;i<n;i++)go(i,i,1<<i,1);
 return total;
}
for(const n of [7,11,19]){
 const sq=new Set(Array.from({length:n-1},(_,i)=>(i+1)**2%n));
 const A=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i===j?0:sq.has((j-i+n)%n)?1:-1));
 test(A);
 const fall=k=>Array.from({length:k},(_,i)=>n-i).reduce((x,y)=>x*y,1);
 for(let m=0;m<(n===7?128:64);m++){
  seed=(1664525*seed+1013904223)>>>0;
  const b=n===7?m:seed, s=i=>(b>>i&1)?-1:1;
  const S=A.map((a,i)=>a.map((x,j)=>x*s(i)*s(j)));
  if(160*cycle(S,5)-fall(5)!==40*(n-2)*(n-3)*(cycle(S,3)-fall(3)/24))throw Error("conditional slope");
  switched++;
 }
}
console.log({pathChecks,small,switched});
```
