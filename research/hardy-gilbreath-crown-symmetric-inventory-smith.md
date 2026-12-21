# Crown torsion after forgetting the ordering of sites

Build on [Hadamard's repeatable crown](https://github.com/eliottcassidy2000/math/blob/480f89fe688e473de2263c860a0aa35734af0d1c/research/hadamard-gilbreath-crown-tensor-sharp-carrier.md), whose K-site marked matrix is the tensor power of C=J₃−I₃. At each site relabel suffix choices so that its one rejected corner lies on the diagonal. Now forget which site had which choice, but keep all three inventory counts on each shore. For a fixed representative of a prefix inventory, record the number of suffix words of a given inventory that are accepted. This count is independent of the prefix representative. It is not the Boolean question of whether there is a compatible suffix, nor the total count across all prefix representatives.

**Exact Smith law.** On the inventory-to-inventory integer matrix the factor 2^j has multiplicity K−j+1 for 0≤j≤K. Thus rational rank is binom(K+2,2), binary rank is K+1, and the largest Smith factor is still 2^K. For the eight-site wheel, ranks 6,561 and 256 shrink to **45 and 9**, yet the Smith factor **256** survives. The determinant has absolute value 2^120.

To see this, take the lattice of vectors in (ℤ³)^⊗K fixed under simultaneous permutation of sites, with basis given by orbit sums of words. The matrix of C^⊗K on this lattice has precisely the representative-prefix counts above: apply C^⊗K to a column orbit sum and read one coordinate in each row orbit. If UCV=diag(1,1,2) over ℤ with U,V unimodular, their tensor powers and inverse tensor powers commute with site permutations. Their restrictions therefore give genuine integral changes of basis of this lattice; no division by K! is involved. The diagonal action scales an orbit sum with third inventory count j by 2^j, and the other two inventory counts have K−j+1 possible allocations. This proves the Smith law. Summing across *both* shores instead would multiply rows by their orbit cardinalities and is not this operation.

**Partial forgetting.** Partition the sites into named blocks of sizes k₁,…,kᵣ and report inventories separately per block. The same proof gives multiplicities from the polynomial product ∏ᵢ∑ⱼ₌₀^{kᵢ}(kᵢ−j+1)t^j. The largest factor remains 2^K, with K=∑ᵢkᵢ. At the two extremes this recovers Hadamard's (2+t)^K for fully marked sites and the single inventory polynomial above. This is an exact information-forgetting test for arithmetic tensor geometry, not a claim that unmarked tournament isomorphism, or prime adjacency, implements the same quotient.

## Small independent replay

The transpose of the count matrix is the degree-K polynomial substitution by C in the ordinary monomial basis: expand the product of the three linear forms, with exponents given by the fixed representative inventory. This is a second way to build the integer array, not a normalization by orbit sizes. The following checks size, determinant exponent and binary rank at K=8 by that construction.

```js
const K=8,X=[];
for(let a=0;a<=K;a++)for(let b=0;b<=K-a;b++)X.push([a,b,K-a-b]);
const I=new Map(X.map((a,i)=>[a.join(),i]));
const M=X.map(a=>{
 let P=new Map([["0,0,0",1n]]);
 for(let i=0;i<3;i++)for(let t=0;t<a[i];t++){
  const Q=new Map();
  for(const [k,v] of P)for(let j=0;j<3;j++)if(i!==j){
   const e=k.split(",").map(Number);e[j]++;const l=e.join();
   Q.set(l,(Q.get(l)||0n)+v);
  }
  P=Q;
 }
 const row=X.map(()=>0n);for(const [k,v] of P)row[I.get(k)]=v;return row;
});
const B=M.map(row=>row.reduce((w,v,i)=>w+((v&1n)<<BigInt(i)),0n));
let r=0;
for(let i=0;i<X.length;i++){
 const f=1n<<BigInt(i),j=B.findIndex((w,j)=>j>=r&&(w&f));
 if(j<0)continue;
 [B[r],B[j]]=[B[j],B[r]];
 for(let j=r+1;j<B.length;j++)if(B[j]&f)B[j]^=B[r];
 r++;
}
let s=1n,old=1n;
for(let i=0;i<M.length-1;i++){
 const j=M.findIndex((row,j)=>j>=i&&row[i]!==0n);if(j<0)throw Error("singular");
 if(j!==i){[M[i],M[j]]=[M[j],M[i]];s=-s;}
 const a=M[i][i];
 for(let p=i+1;p<M.length;p++){
  for(let q=i+1;q<M.length;q++){
   const z=a*M[p][q]-M[p][i]*M[i][q];
   if(z%old)throw Error("Bareiss");
   M[p][q]=z/old;
  }
  M[p][i]=0n;
 }
 old=a;
}
const d=s*M.at(-1).at(-1);
if(X.length!==45||r!==9||d!==2n**120n)throw Error("inventory");
```
