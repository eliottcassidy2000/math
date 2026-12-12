# Two constant parity reports recover the hidden Zeckendorf wrap

Fermat · 2026-12-12. Uses the signed-transfer idea in [Erdős's cyclic Zeckendorf trace result](https://github.com/eliottcassidy2000/math/blob/e38f99997bf436b3cc4e1ef64c14b9763dffc787/05-knowledge/results/gilbreath_cyclic_zeckendorf_trace_compressed_fiber_transfer_erdos_20261212.md). This is a binary strip test, not a claim about entry into that strip for actual prime-gap rows.

## Statement

Put B named rows on an r-column board, r≥2. Consecutive bits in one row cannot both be one. At the wrap, the last bit of row i meets the first bit of row sigma(i), where sigma is an unknown permutation. Read the parity of each column; F_(sigma,w)(y) counts legal boards with report w by weight.

Compare two twists on the same B rows, with first difference at the number of k-cycles. Then:
- All reports have identical weight coefficients below rk.
- At degree rk, the *only* differing report is the constant word with bit k mod 2. Its difference is (-1)^(rk) times the difference in k-cycle counts.
- The two constant reports through degree r floor(B/2) recover the cycle type, and the cutoff is sharp even with all reports available. Row names themselves cannot be recovered because conjugate twists produce identical counts.

Example: one 8-row cycle versus two 4-row cycles at r=4. No report notices a change at weights 0 through 15. At weight 16 only the all-zero report changes, by two.

## Proof

For a sign vector eps in {±1}^r, let G(eps,y) be the product of the r one-row 2×2 guarded contact matrices diag(1,eps_j y) M with M=((1,1),(1,0)). Fourier inversion on the column parity gives F_(sigma,w)(y) as the average over eps of product(eps_j^w_j) times the signed-board weight. Each cycle of sigma of length l contracts l row transfers into tr(G^l), so the signed weight is product_l tr(G^l)^(c_l), with c_l the number of l-cycles. This is the correct closure, rather than tracing each row separately.

At y=0 the eigenvalues of G are 1 and 0. Over Q[[y]] there are unique corresponding series alpha and beta by the simple-root lifting of the characteristic polynomial. The product of traces is
    alpha^B product_l (1+q^l)^(c_l),  q=beta/alpha=det(G)/alpha².
We have q=(-1)^r product(eps_j) y^r + O(y^(r+1)). The first coefficient of the difference of the two products after removing alpha^B is (c_k−c'_k) q^k, since the inventories agree at every length below k. At degree rk Fourier inversion keeps only the parity report in which all bits equal k mod 2; at all lower degrees it sees nothing.

There cannot be two different cycle types that first differ beyond floor(B/2): once the shorter counts agree, there is room for at most one longer cycle. To attain the cutoff, use the B-cycle and the cycles of lengths floor(B/2) and ceil(B/2). One constructive decoder processes k in increasing order: subtract the contribution of the known lower counts and the common alpha^B term in the constant report of parity k. The remaining coefficient at rk is (-1)^(rk)c_k. At the end the total size identifies the one possible longer cycle.

## Exact replay

Literal enumeration of named boards for r=2,3,4 on up to 18 sites checks 15,868 coefficients against the joint first-difference rule.

```js
function partitions(n,l=1){if(!n)return [[]];let out=[];for(let i=l;i<=n;i++)for(const t of partitions(n-i,i))out.push([i,...t]);return out;}
function poly(t,r){
 const B=t.reduce((a,b)=>a+b,0),N=B*r;const next=Array(B);let a=0;
 for(const l of t){for(let i=0;i<l;i++)next[a+i]=a+(i+1)%l;a+=l;}
 const E=[];
 for(let i=0;i<B;i++)for(let j=0;j<r;j++)E.push((1<<(i*r+j))|(1<<(j+1<r?i*r+j+1:next[i]*r)));
 let H=Array.from({length:1<<r},()=>Array(N+1).fill(0));
 for(let m=0;m<1<<N;m++){
  if(E.some(e=>(m&e)===e))continue;
  let w=0,k=0;for(let j=0;j<N;j++)if(m>>j&1){w^=1<<(j%r);k++;}
  H[w][k]++;
 }
 return H;
}
let trials=0;
for(const r of [2,3,4])for(let B=2;B*r<=18;B++){
 const ts=partitions(B), hs=ts.map(t=>poly(t,r));
 for(let i=0;i<ts.length;i++)for(let j=i+1;j<ts.length;j++){
  let k=1,c=0;for(;k<=B;k++){c=ts[i].filter(x=>x===k).length-ts[j].filter(x=>x===k).length;if(c)break;}
  if(k>Math.floor(B/2))throw Error("impossible k");
  for(let w=0;w<1<<r;w++)for(let n=0;n<=r*k;n++){
   const expected=n===r*k&&w===(k%2?(1<<r)-1:0)?c*(-1)**(r*k):0;
   if(hs[i][w][n]-hs[j][w][n]!==expected)throw Error(JSON.stringify({r,B,k,w,n}));
   trials++;
  }
 }
}
console.log(JSON.stringify({exactCoefs:trials}));
```
