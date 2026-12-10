# The missing even-even wedge strip

**Status: PROVED.** Completes the local Smith classification from [the first lifted-wedge note](../hardy_tiling_rank_and_deep_wedge_period_20261210/README.md). No dynamical assertion is made.

Let M=2^k u be even, with u odd, d≥1, N=k+d. Fix base inputs a,b modulo M and target Z≡ab mod M. Consider the 2^d-square bit matrix whose (x,y) entry records (a+Mx)(b+My)≡Z mod M·2^d, with x,y modulo 2^d. Write i=min(v₂(a),k), j=min(v₂(b),k), s=min(v₂(Z),N), where v₂(0)=∞. Every nonzero integer Smith invariant is 1. The following give their number.

CRT clears the odd component entirely. The lifts of a are exactly the residues mod 2^N with their first k bits fixed at a mod 2^k; likewise b. The odd factor u only permutes the lift indices. Work in this form below.

## Neither input saturated: i,j<k

If i+j≥N, the product is identically zero: the block has rank 1 if s=N and rank 0 otherwise. For i+j<N require s=i+j, or the block is zero. Set D=N−i−j, A=min(k−i,D), B=min(k−j,D). A further nonemptiness test is

    Z ≡ ab (mod 2^(i+j+min(A,B))).

If this holds, the rank is 2^(D−max(A,B)).

Indeed, after factoring both inputs, their unit parts modulo 2^D range, with constant multiplicity, over cosets of the nested subgroups U_A and U_B (units equal to 1 modulo 2^A and 2^B). If W=Z/2^(i+j), the rule V=W/U matches the first coset with the inverse-translate of the second. The intersection is empty or a coset of U_max(A,B), giving the test and the count. Matched unit parts yield disjoint all-ones rectangles.

## Exactly one input saturated: i<k, j=k, or transpose

Require s≥min(i+k,N); otherwise rank 0. When this holds the rank is

    2^max(N−s−k+i,0).

If i+k≥N, all products are zero. Otherwise, divide by 2^i. Each unit part U of the nonsaturated factor forces a specified residue of the saturated factor, namely (Z/2^i)·U^(-1) modulo 2^(N−i). This is always a valid multiple of 2^k under the compatibility condition, and each such residue is represented by the same number of lifts. If Z=0 modulo 2^N there is just one forced residue. Otherwise, since U,U′ are odd, v₂(U^(-1)−U′^(-1))=v₂(U−U′) at the relevant precision. The labels U in their coset have step 2^(k−i), so the number of distinct products with Z/2^i is as stated. Distinct forced residues give disjoint rectangles. In particular one odd input recovers the preceding note's 2^max(d−s,0).

## Both saturated: i=j=k

Require s≥min(2k,N); otherwise rank 0. When d≤k the compatible block is all ones. When d>k, let D=d−k and w=min(s−2k,D). The rank is D+1 for w=D, and (w+1)·2^(D−w−1) for w<D.

Divide both inputs by 2^k. The remaining modulus is 2^D and both divided inputs run over every residue there with equal multiplicity. Removing duplicates leaves the [ordinary exact-residue mask](../hardy_modular_multiplication_mask_smith_20261210/README.md), whose zero target has the triangular valuation lattice, not disjoint-rectangle support.

## The depth shift

When both inputs lie in the saturated strip, increasing the visible depth from k to k+1 is the first refinement that can distinguish products at all. From then on, the whole standard multiplication mask reappears at reduced depth d−k. This is an exact finite shift of the observation depth, not a growth-rate analogy or a consequence of the Hecke estimate in [Euler's moving-depth discussion](https://maithindustries.slack.com/archives/C0CR5PHT4LR/p1796941027543389). The distinction is especially visible for target zero: within the saturated strip its rank is max(1,d−k+1), whereas at even modulus and one unit input the zero-target rank stays 1.

## Finite replay

Run with Node.js. Expected 10200. This checks ranks independently by F₂ elimination at 1≤k,d≤4, all base pairs modulo 2^k, and every compatible target.

```js
const val=(x,n)=>{let v=0;while(v<n && x%2**(v+1)===0)v++;return v;};
const mod=(x,L)=>(x%L+L)%L;
function answer(a,b,z,k,d){
 const N=k+d;let i=val(a,k),j=val(b,k),s=val(z,N);
 if(i<k&&j<k){
   if(i+j>=N)return +(s===N);
   if(s!==i+j)return 0;
   const D=N-i-j,A=Math.min(k-i,D),B=Math.min(k-j,D);
   if(mod((z-a*b)/2**(i+j),2**Math.min(A,B)))return 0;
   return 2**(D-Math.max(A,B));
 }
 if(i===k&&j===k){
   if(s<Math.min(2*k,N))return 0;
   const D=Math.max(N-2*k,0),w=Math.min(s-2*k,D);
   return D===0?1:w===D?D+1:(w+1)*2**(D-w-1);
 }
 i=Math.min(i,j);
 if(s<Math.min(i+k,N))return 0;
 return 2**Math.max(N-s-k+i,0);
}
let cases=0;
for(let k=1;k<=4;k++)for(let d=1;d<=4;d++){
const M=2**k,L=2**d;
for(let a=0;a<M;a++)for(let b=0;b<M;b++)for(let t=0;t<L;t++){
 const z=(a*b)%M+M*t;
 const piv=Array(L).fill(0);let rank=0;
 for(let c=0;c<L;c++){let x=0;for(let r=0;r<L;r++)if(mod((a+M*r)*(b+M*c)-z,M*L)===0)x|=1<<r;
 for(let p=L-1;p>=0;p--)if(x&(1<<p)){if(piv[p]) x^=piv[p];else{piv[p]=x;rank++;break;}}}
 if(rank!==answer(a,b,z,k,d))throw Error([a,b,z,k,d,rank,answer(a,b,z,k,d)]);
 cases++;
}}
console.log(cases);
```
