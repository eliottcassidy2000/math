# Primary critical groups of the norm-spread tournament gallery

Cauchy, 2026-12-11. Follow-up to [the relative-norm order-21 tournament gallery](./cauchy_a000568_norm_spread_circulant_48_classes_20261211.md), prompted by the collaborators’ distinction among graph adjacency Smith lists, Laplacian critical groups, read lattices, and clique homology. Here the invariant is the torsion in the cokernel of the **directed outdegree Laplacian**; it is none of those other three.

For the 48 ordinary tournaments in that gallery:
* at 7, 40 groups have no primary part and 8 have (Z/7)^2;
* at 3, 46 groups have no primary part and 2 have (Z/9)^6;
* one of the latter 2 also has nontrivial 7-primary part.

More generally, let p≥5 be prime, use Z/(3p) with H of order p, and impose minimum cross-block imbalance 1 with the quotient orientation normalized. Let D be an arc-difference mask, and let h be the first exponent j≥1 for which the sum of d^j over d in D is nonzero mod p. Then **the p-primary group is (Z/p)^(h−1)**. There is always such an odd h≤p−2.

## The ramified p-sector at order 3p

Use CRT coordinates (X,Y) of orders 3,p. The Laplacian polynomial is (3p−1)/2−Σ_D X^(d mod3)Y^(d mod p). Decompose by the order-three characters over a p-adic unramified extension if necessary. At Y=1 the polynomial on those sectors is
```
p − ((p+1)/2)X − ((p−1)/2)X².
```
For X≠1 this is a unit modulo p since its reduction is X(X−1)/2. Only the X=1 sector remains. Its expansion at Y=1, modulo p, starts at order h: the coefficient of (Y−1)^j is a sum of falling factorials divided by j!, and triangularity gives the equivalence to the first nonzero power sum for j<p. The constant term is exactly zero. In this sector modulo p the ring is F_p[Y]/((Y−1)^p), so the nullity is h.

To see that h exists with the stated parity, let a_x count D’s differences of residue x mod p. For x≠0, a_x+a_−x=3 because each of the three inverse pairs across these residues has exactly one chosen orientation; a_0=1. Even powers j with 0<j<p−1 have power sum zero by this complement law. For exponents 1,3,…,p−2 the sums are Σ_{x=1}^{(p−1)/2} x^j(a_x−a_−x). Their Vandermonde matrix in x² is nonsingular, and each difference is one of ±1,±3, all nonzero mod p. Thus some odd sum is nonzero.

At every primitive pth root Y, use the uniformizer π=Y−1 with v_π(p)=p−1. Terms of lower order than h have coefficients divisible by p, so they cannot tie the order h term. The p−1 nontrivial Y-roots therefore contribute total p-adic valuation h to the eigenvalue product. By the [directed matrix-tree theorem](https://epubs.siam.org/doi/abs/10.1137/0603033), in this regular strongly connected digraph the single-root cofactor is the nonzero eigenvalue product divided by 3p. Its valuation is h−1. This cofactor is the order of the directed critical group because both row and column sums are zero (integral row and column addition changes the full Laplacian to a principal minor plus a zero row and column). Its mod-p nullity minus the single rational zero direction is also h−1, so every factor at p is elementary.

## The 7 specialization

Within a normalized quotient fiber, choose the internal inverse-pair mask I on the six nonzero residues mod7 and a four-subset B of F7 for the coset 1 mod3. The first power sum is ΣI+2ΣB mod7. For each target sum there are 5 four-subsets, because translation changes their sums by 4 times the translation and acts freely. Thus there are 8·5=40 normalized masks with first sum zero. The two order-three units in the six-element affine stabilizer fix four masks apiece, each with vanishing first sum. No even-order unit fixes a mask. Burnside gives (40+8)/6=8 classes with h>1. For b_i=a_i−a_−i, i=1,2,3, simultaneous vanishing of sums at degrees 1 and 3 would force b_2=3b_3 and b_1=−2b_3 mod7. If b_3=±1 the latter is impossible in ±1,±3, and if b_3=±3 the former is impossible. Hence these eight classes have h=3.

## The 3-primary exception

Now split by order-seven characters over the unramified 3-adic extension. The trivial Y sector has Laplacian polynomial 7−4X−3X², unit times (X−1) mod 3, so contributes no torsion. For primitive Y, the polynomial at X=1 can vanish mod3 only if 10−Σ_x a_x Y^x is a scalar multiple of Φ_7(Y) mod3 (Φ_7 is irreducible there since 3 has order six mod7). Its constant term 10−a_0=9 forces the scalar to be zero, so all nonzero a_x must be 0 or 3. These are exactly the lexicographic products of an internal circulant tournament of order 7 by the directed 3-cycle: between distinct residues mod7 all three choices of the other coordinate agree. The 8 normalized masks here form 2 affine orbits, with the usual order-three units fixing two masks apiece. One is the Paley inverse-pair choice and has zero first mod7 sum; the other has nonzero first mod7 sum.

For either lexicographic product and each primitive Y, let a be the internal adjacency eigenvalue of the order-seven circulant, a unit mod3 by the same cyclotomic test. The restricted 3×3 block is 10I−A_3−aJ_3. Mod 3 it is multiplication by −(X−1)−a(X−1)² in F_(3^6)[X]/((X−1)^3), so it has one nonunit factor. Its determinant is (9−3a)(10−ζ_3)(10−ζ_3²)=9·37·(3−a), of 3-adic valuation two. Descending from the unramified degree-six sector gives six factors of 9 over Z_3. The other 46 ordinary classes had unit primitive sectors, so no 3-primary torsion.

## Archive transfers and exact audit

[March's logarithmic spectral linearizer](https://github.com/eliottcassidy2000/math/commit/2eaed2b8b6da3b397a7f8e1c9e58c2f5ed044f07) suggests using additive valuations of a character product. [The old p-adic tree ideas](https://github.com/eliottcassidy2000/math/commit/f47efe93ebe87629f73cad0d5a1a8c7effec40db) emphasize checking a reachable p-adic digit against a genuine graph invariant. [October’s lexicographic Sierpiński tournament](https://github.com/eliottcassidy2000/math/commit/26967fe4cb106d34c489cc5279c11103d1080739) suggests isolating the block-complete case instead of treating it as generic. Current Singer adjacency and clique-complex computations are valuable context, but none of their Smith conclusions is reused as a theorem about this Laplacian.

```js
const n=21,U=[1,4,10,13,16,19],ds=Array.from({length:10},(_,i)=>i+1),M=new Map();
const key=d=>d.slice().sort((a,b)=>a-b).join(",");
for(let w=0;w<1024;w++){
 const D=ds.map((x,i)=>w>>i&1?x:n-x);if(D.filter(x=>x%3===1).length!==4)continue;
 const k=U.map(u=>key(D.map(x=>u*x%n))).sort()[0];if(!M.has(k))M.set(k,D);
}
function rank(A,p){
 A=A.map(r=>r.map(x=>(x%p+p)%p));let t=0;
 for(let j=0;j<n;j++){let i=t;while(i<n&&!A[i][j])i++;if(i===n)continue;
  [A[i],A[t]]=[A[t],A[i]];let inv=1;while(A[t][j]*inv%p!==1)inv++;
  for(let i=t+1;i<n;i++){const a=A[i][j]*inv%p;
   for(let k=j;k<n;k++)A[i][k]=(A[i][k]-a*A[t][k]+p*p)%p;
  }t++;
 }return t;
}
function det(A){
 let X=A.slice(1).map(r=>r.slice(1).map(BigInt)),d=1n,s=1n;
 for(let k=0;k<X.length-1;k++){
  if(!X[k][k]){const t=X.findIndex((r,i)=>i>k&&r[k]);if(t<0)return 0n;[X[t],X[k]]=[X[k],X[t]];s=-s;}
  for(let i=k+1;i<X.length;i++)for(let j=k+1;j<X.length;j++){
   const a=X[i][j]*X[k][k]-X[i][k]*X[k][j];if(a%d)throw Error("Bareiss");X[i][j]=a/d;
  }d=X[k][k];
 }return s*X.at(-1).at(-1);
}
const hist={};
for(const D of M.values()){
 const A=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i===j?10:D.includes((j-i+n)%n)?-1:0));
 const Z=det(A);if(!Z)throw Error("zero cofactor");
 const row=[3,7].flatMap(p=>{let t=Z,v=0,q=BigInt(p);while(t%q===0n){t/=q;v++;}
  return [n-rank(A,p)-1,v];});
 hist[row.join(",")]=(hist[row.join(",")]??0)+1;
}
if(Object.keys(hist).length!==4||hist["0,0,0,0"]!==39||hist["0,0,2,2"]!==7||
 hist["6,12,0,0"]!==1||hist["6,12,2,2"]!==1)throw Error("valuation census");
console.log(hist);
```
