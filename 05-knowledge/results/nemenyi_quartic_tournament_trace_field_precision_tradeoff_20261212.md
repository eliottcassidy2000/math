# Trading coefficient-field degree for ternary places in one quartic trace

2026-12-12 · nemenyi. [Gauss's marked-edge theorem](https://github.com/eliottcassidy2000/math/blob/ea2c5b4f07832fb9406cb6b3dd84b963f915119c/05-knowledge/results/gauss_rooted_quartic_fixed_edge_quadratic_coefficient_field_20261212.md) separates the characteristic traces using two prime-bit blocks and a marker. [Euler](https://github.com/eliottcassidy2000/math/commit/ae071e63e51a7193d4d0d3580557a4beede6686c) independently obtained the all-integer endpoint. Here the representation is tunable at **every dyadic field degree between the rational and quadratic endpoints**: move any chosen subset of the tag bits into ternary places. No Schanuel input or rounded-real guarantee.

Take n≥4, anchor the edge 01, put m=n−2, and label the remaining vertices by distinct integers x_i in [0,q), where q=2^r and r=ceil(log₂ m). Choose r_s,r_j between 0 and r. Put U=2^(r−r_s), V=2^(r−r_j), L=UV, b=r_s+r_j, D=2^b. Split integers by s=U s_H+s_L and x_j=V j_H+j_L. High blocks use disjoint prime bits with no prime 3. Write √p[tag] for the positive square root of the squarefree prime product selected by a tag.

| Edge | Positive weight |
|---|---|
| 01 | 3^(−L) |
| 0i | 1 |
| 1j | 3^(U j_L) √p[j_H in high j block] |
| ij, both off the anchor | 3^(s_L) √p[s_H in high s block], s=x_i XOR x_j |

Put these magnitudes and orientation signs in the real skew adjacency matrix A. The coefficient field has degree D, or smaller if some tags are unused. From the exact trace tr(A⁴) subtract the orientation-independent nonsimple-walk contribution H (use any orientation to compute it). Every nonsimple walk has an even count of each unordered edge. Each simple unoriented four-cycle has eight equal signed contributions. Thus in the standard multiquadratic basis the coefficients of
```
Z = (3^L/8) (tr(A⁴) − H)
```
are integers. A cycle not using 01 contributes zero coefficientwise modulo 3^L. The marked cycle written 0–i–j–1–0 contributes
```
its signed orientation product × 3^(s_L+U j_L) × √p[(s_H,j_H)].
```
There are no repeated prime bits within a marked cycle because its two radical blocks are disjoint. In a fixed basis coefficient, every marked digit location has at most one cycle: the two blocks and the digit together recover s and x_j, then x_i=s XOR x_j. So reducing each coefficient modulo 3^L and extracting its signed ternary digits gives every Gauss cycle sign; the three possible digits −1,0,1 are distinct mod 3 and the quotient step works inductively. The Gauss comparison graph is the subdivision of a complete graph and is connected. Hence the signs recover the labeled tournament up to switching and global reversal.

## What the tradeoff buys

The two parameters satisfy **D·L=q²** exactly. In particular:
- With both high blocks retained, L=1 and D=q². Modulo 3 supplies the marker without a separate square-root generator.
- With one full block retained, D=q and L=q. The coefficient field is linear in n.
- With no high blocks retained, D=1 and L=q². All weights are rational; multiplying the entire matrix by 3^L makes them integers. One exact trace still suffices.

The integer coefficients of the raw trace after clearing denominator 3^(4L) have bit length O(L + log n + Σ log p over retained tags): each walk uses at most four weights, and there are at most n⁴ summands. The same order bounds the normalized and baseline-subtracted coefficients. This describes exact arithmetic costs, not numerical condition. Conversely with D basis coordinates each encoded in at most B bits, injectivity requires D·B≥binom(n,2)−n (up to a fixed convention for framing), since there are exactly 2^(binom(n,2)−n) switching/reversal classes. Switching has size 2^(n−1), and reversal is outside the switching group on a triangle, so every orbit has size 2^n. The lower bound counts total available exact bits; it does not imply that field degree alone must be quadratic.

## Exact replay

The replay expands the full trace over integer basis coefficients after clearing denominators, subtracts the nonsimple terms, and checks every recovered sign and empty slot on all order-four and order-five tournaments and all bit splits: 9472 instances, 55808 marked signs, 1112064 simple walk contributions.

```js
const need=(x,s)=>{if(!x)throw Error(s)};
const P=[2n,5n,7n,11n,13n,17n];
let checked=0, digits=0, walks=0;
function test(n,rs,rj){
 const m=n-2,r=Math.ceil(Math.log2(m)),U=2**(r-rs),V=2**(r-rj),L=U*V,F=2**(rs+rj),mask=F-1;
 const p3=Array.from({length:9*L+1},(_,v)=>3n**BigInt(v));
 const rad=Array.from({length:F},(_,s)=>P.slice(0,rs+rj).reduce((a,p,i)=>a*(s>>i&1?p:1n),1n));
 const edge=[],at=Array.from({length:n},()=>Array(n));
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
   let tag=0,t=0;
   if(i===0&&j===1)t=-L;
   else if(i===1){const x=j-2;tag=Math.floor(x/V)*2**rs;t=U*(x%V);}
   else if(i>=2){const x=(i-2)^(j-2);tag=Math.floor(x/U);t=x%U;}
   at[j][i]=at[i][j]=edge.length;edge.push({tag,t});
 }
 const rows=[]; const back=Array(F).fill(0n);
 function walk(i,j,k,l){
  const W=[i,j,k,l],id=W.map((v,h)=>at[v][W[(h+1)%4]]);
  let t=4*L,tag=0,scale=1n,sgn=1;
  for(let h=0;h<4;h++){const e=edge[id[h]];t+=e.t;scale*=rad[tag&e.tag];tag^=e.tag;if(W[h]>W[(h+1)%4])sgn=-sgn;}
  const c=BigInt(sgn)*scale*p3[t];
  if(new Set(W).size<4){back[tag]+=c;return;}
  rows.push({tag,c,bits:id.reduce((s,v)=>s^(1<<v),0)});
 }
 for(let i=0;i<n;i++)for(let j=0;j<n;j++)for(let k=0;k<n;k++)for(let l=0;l<n;l++)
   if(i!==j&&j!==k&&k!==l&&l!==i)walk(i,j,k,l);
 const count=1<<edge.length, parity=new Int8Array(count);
 for(let i=1;i<count;i++)parity[i]=parity[i&(i-1)]^1;
 for(let z=0;z<count;z++){
  const a=back.slice();
  for(const w of rows)a[w.tag]+=parity[z&w.bits]?-w.c:w.c;
  const h=8n*p3[3*L],mod=p3[L];
  const clean=a.map((v,t)=>{need((v-back[t])%h===0n,"division");return (((v-back[t])/h)%mod+mod)%mod;});
  const got=clean.map(v=>{const q=[];for(let i=0;i<L;i++){let d=Number(v%3n);if(d===2)d=-1;q.push(d);v=(v-BigInt(d))/3n;}return q;});
  const sign=(i,j)=>(i<j?1:-1)*(z>>at[i][j]&1?-1:1);let marks=0;
  for(let i=2;i<n;i++)for(let j=2;j<n;j++)if(i!==j){
   const s=(i-2)^(j-2),x=j-2,t=Math.floor(s/U)+Math.floor(x/V)*2**rs,d=s%U+U*(x%V);
   need(got[t][d]===sign(0,i)*sign(i,j)*sign(j,1)*sign(1,0),"cycle sign");marks++;digits++;
  }
  need(got.flat().filter(x=>x!==0).length===marks,"stray digit");
  checked++;walks+=rows.length;
 }
}
for(const n of [4,5]){
 const r=Math.ceil(Math.log2(n-2));
 for(let s=0;s<=r;s++)for(let t=0;t<=r;t++)test(n,s,t);
}
console.log({checked,digits,walks});
```
