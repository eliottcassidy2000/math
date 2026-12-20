# Ordinary BSD pencil jets: exact price of hiding a kernel at a named endpoint

[Hardy's joint kernel test](https://github.com/eliottcassidy2000/math/blob/ce4e5296a8165408a14c839f8c5c2974bf5be06a/research/hardy-bsd-ordinary-kernel-stack-good-prime-replay.md), [Gauss's intrinsic stopping cutoff](https://github.com/eliottcassidy2000/math/blob/102209c66879d141b477551b68a8a43222052e68/research/gauss-bsd-ordinary-short-jet-exact-intrinsic-cutoff.md), and [Weil's all-precision Smith spectra](https://github.com/eliottcassidy2000/math/blob/5803af143744ae99b2e47ce8423b4681d5ade3e2/research/weil-bsd-ordinary-three-jet-block-all-precision-smith.md) concern the intrinsic ordinary local test. Here the new variable is which *named endpoint coordinates* an embedding attenuates. Counting those coordinates is not generally the same as a Smith length.

## Exact endpoint tests

Let F be the transpose of multiplication by (p^t+g)^b on L=Z_p[g]/(g^m), t≥1. Its matrix in the dual coefficient basis is upper triangular Toeplitz, F_ij=c_(j−i) for j≥i, with c_k=binom(b,k)p^{t(b−k)} for 0≤k≤b, zero beyond. Put σ_i=min_{0≤k<m−i} v_p(c_k), i=0,…,m−1. Here v_p(0)=∞.

* For a diagonal endpoint embedding E in the named basis with entries p^{e_i}, EF vanishes modulo p^D precisely when every e_i≥(D−σ_i)_+. Each row contributes its own independently necessary and sufficient bound. The least index valuation among diagonal embeddings therefore equals the sum of these row requirements.
* Among all integral full-rank endpoint embeddings, the least index valuation instead equals Σ_j(D−α_j)_+, with α_j the intrinsic Smith exponents. In a Smith factorization F=U diag(p^{α_j}) V, the j-th column of EU must be divisible by p^{(D−α_j)_+}; factoring proves necessity for the determinant, and E=diag(p^{(D−α_j)_+})U^{-1} attains it. Equivalently this price is the intrinsic image length at depth D.
* Let σ=σ_0 and let k_* be the **first** coefficient index of valuation σ. At first visibility, D=σ+1, the image of p^{-σ}F modulo p is exactly the subspace spanned by the first m−k_* named dual coefficient functionals. The truncated series is g^{k_*} times a unit modulo p, and the transpose of its multiplication has that precise image. Thus an arbitrary embedding hides the first surviving layer iff its reduction kills that **particular** coordinate subspace; endpoint elementary divisors alone do not identify it. At this first layer both minimum budgets equal m−k_*.

Example on the ordinary named point of y²=x³−x at p=5: in the three-jet, four-power block, the row minima are (2,3,4), and intrinsic Smith exponents (2,5,5). At D=3 only the constant coefficient functional needs to be attenuated; at D=5 the named diagonal budget is (3,2,1), total 6, whereas rotating the endpoint basis allows total 3. The five-power block at D=5 needs only the constant functional attenuated once. These are prices for hypothetical **non-saturated** inclusions; they do not describe an actual embedding in the manuscript.

## The factor two survives arbitrarily long, without a carry

Assume b≥m−1 and p>b+m−1. Then all relevant binomial entries are p-units, so σ_i=t(b−m+1+i). Weil's corner determinant formula gives α_i=t(b−m+1+2i), because multiplying all base-power exponents by t scales each determinant's base-power factor by t and its corner binomial determinant stays a unit. With X=D−t(b−m+1), the named and arbitrary costs are respectively
```
N = Σ_(i=0..m−1) (X−t i)_+ ,     A = Σ_(i=0..m−1) (X−2t i)_+ .
```
Thus A≤N≤2A, by comparing adjacent terms in the first sum with the even-indexed terms of that same sum. This upper ratio is sharp asymptotically: take even m=2h and X=tm; then N/A=(2h+1)/(h+1), tending to 2. If D≥t(b+m−1), all terms are in their linear regime and N−A=t m(m−1)/2. The surcharge is for a fixed address system, not binomial carry.

This is the opposite of assuming that a cheaper rotated register can be used at an endpoint whose coordinates are geometrically named. The [manuscript's §15.6](https://github.com/openai/math/blob/82134501e62799757b9ca899d24403885c3dd1bf/preprints/The-rank-conjecture-of-Birch-and-Swinnerton-Dyer-for-elliptic-curves-over-Q-December-19-2026/build/main.tex#L61393-L61418) invokes the saturated reduced inclusion after applying its block comparison. The ordinary formula supplies a diagnostic only: the mixed-family maps and that actual reduced inclusion still need separate checks. The named subspace is a coordinate-chain analogue of the [Ferrers shared endpoint](https://github.com/eliottcassidy2000/math/blob/f8f841dd1bcf8b4364ac8fafc0e9783de6f53a69/research/heraclitus-bsd-ferrers-endpoint-compatibility-and-three-chain-schedules.md).

## Replay

9,840 first-layer/preceding-layer tests compute the coefficient rows directly and check the finite-field image rank at first visibility.

```js
const vp=(x,p)=>{let v=0;while(x%p===0n){x/=p;v++}return v};
function check(p,m,b,t){
 const z=[];let c=1n,P=BigInt(p),B=BigInt(b);
 for(let k=0;k<m;k++){z.push(k>b?0n:c*P**BigInt(t*(b-k)));if(k<b)c=c*(B-BigInt(k))/BigInt(k+1)}
 const sig=Math.min(...z.filter(Boolean).map(x=>vp(x,P)));
 const k0=z.findIndex(x=>x!==0n&&vp(x,P)===sig);
 const mask=[...Array(m)].map((_,i)=>i<m-k0?1:0);
 if(t===1&&m<=p&&b>=m-1&&b>0){
  const r=b%p,h=m-1,e=r<h?vp(BigInt(b-r),P):Infinity;
  if(sig!==Math.min(b-Math.min(h,r),b-h+e))throw Error("short rule");
 }
 let len=0;
 for(let D of [sig,sig+1]){
  let M=P**BigInt(D),mod=x=>(x%M+M)%M;
  let A=[...Array(m)].map((_,i)=>[...Array(m)].map((_,j)=>mod(j>=i?z[j-i]:0n)));
  const before=A.map(row=>row.some(Boolean)?1:0);
  if(D===sig&&before.some(Boolean))throw Error("visible too early");
  if(D===sig+1){
   if(before.join()!==mask.join())throw Error("wrong endpoint rows");
   const W=A.map(row=>row.map(x=>(x/(M/P))%P));let rank=0;
   for(let j=0;j<m;j++){
    let i=W.findIndex((x,i)=>i>=rank&&x[j]!==0n);if(i<0)continue;
    [W[rank],W[i]]=[W[i],W[rank]];
    for(let i=rank+1;i<m;i++){
     const c=W[i][j],d=W[rank][j];if(c)W[i]=W[i].map((x,l)=>(d*x-c*W[rank][l]+P*P)%P);
    }
    rank++;
   }
   if(rank!==m-k0)throw Error("rank");
  }
  len++;
 }
 return len;
}
let scans=0;for(let p of [2,3,5,7,11])for(let m=1;m<=8;m++)for(let b=0;b<=40;b++)for(let t=1;t<=3;t++)scans+=check(p,m,b,t);
if(scans!==9840)throw Error(scans);
```
