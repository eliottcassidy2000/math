# First-spill rivals: exact length 53–85, and a two-core aliquot compiler

This goes beyond a finite list of integer seeds. Every search state below represents a full parameter progression. The precedents are the [native-clock reverse forest](https://github.com/eliottcassidy2000/math/blob/00a9cd483df892195f0bbb9219d0ddb23e54a188/05-knowledge/results/session106_collatz_transfer_20261029/reverse/REVERSE_FOREST.md), the [20p aliquot factor-budget search](https://github.com/eliottcassidy2000/math/blob/00a9cd483df892195f0bbb9219d0ddb23e54a188/05-knowledge/results/aliquot_20p_exact_return_search_20261209/README.md), and the [signed 9/8 ascent](https://github.com/eliottcassidy2000/math/blob/3bda13143273aa8cae37490b82d5390428bf8578/research/collatz-signed-table-overlays-pretriple-ascent-and-five-step-join.md). For the ordinary inverse branch formula see [Applegate–Lagarias](https://websites.umich.edu/lagarias/doc/3x%2B1trees.pdf).

## First-spill frontier on the entire m≡1 mod 8 cylinder

Use the plus shortcut T, and set x=8^k m−5, positive m≡1 mod 8. The signed cycle −5→−7→−10→−5 gives the translated dilation 9/8. After (OOE)^k, x reaches 9^k m−5 and the first E lands at y=(9^k m−5)/2. Its incoming edge is even. A fresh rival is a positive seed z<x whose path to y ends odd. The odd inverse of y is 3^(2k−1)m−2. This is why the relevant shadow state after the choice of fresh edge is −2, **not** −5 or a bare list of cycle labels. The fixed point −1 is on the continuation of that shadow; it is not a fresh address.

**Exact minimum lengths**, minimized over the entire positive cylinder:
 
| k | 10 | 11 | 12 | 13 | 14 | 15 | 16 | 17 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| first possible length | 53 | 59 | 65 | 68 | 73 | 76 | 79 | 85 |
| witness parameter m | 37885225 | 89317657 | 1233398865 | 2184405073 | 2361944145 | 487103065 | 683296377 | 21918507081 |

At every k≥18, **no m in the cylinder has a fresh smaller rival of length at most 85** at this spill. These are statements at one specified orbit vertex and do not exclude an earlier or later merge elsewhere.

### Exhaustive affine receipt and its cutoff

A reverse state stores m=u+vt and z=at+b for t≥0. The even inverse doubles z. The odd inverse solves 2z−1=0 mod 3: either all t work, none work, or a unique t=j mod 3 works. In the third case substitute t=j+3T in *both* ledgers before dividing the numerator by 3. Every accepted integer odd inverse is odd, and every represented input is positive. Thus every reverse word produces a full progression or is rejected, without enumerating individual m. The one inequality to check is x−z>0, an affine function of t. It is positive somewhere iff its slope or its intercept is positive. This is the same reciprocal architecture as a forward/reverse receipt: exact image, exact inverse guard, exact ordered endpoint.

A branch can be pruned when, coefficientwise on its progression, 2^d(z+1)≥3^d(x+1), with d the remaining allowance. Every further inverse scales the translate z+1 by at least 2/3, so no extension of length at most d drops below x. This is a proof-based prune, not a score. It parallels the archived aliquot factor-budget fence, which bounds all extensions of a partial factorization rather than sampling cores.

The replay checks k=10,…,43. To pass to every k≥43, fix a word of length L≤85 with r odd steps and numerator carry B≥0. Its inverse at the spill is
 
    z = 2^(L−1) 3^(2k−r) m − (5·2^(L−1)+B)/3^r.
 
Since 2k≥r, legality is independent of k and m: it is exactly the integrality of the final constant, equivalently the valid inverse parity word. If the word is legal and does not work at k=43, its coefficient A=2^(L−1)3^(2k−r) must satisfy A≥8^k, because m is unbounded. Then A−8^k increases with k: the next difference is 9(A−8^k)+8^k. Its constant stays fixed. This propagates nonexistence, without extrapolating the finite table.

## Aliquot: the two-core reverse receipt is sharp at two

For each **marked odd core** u, write S_u=σ(u) and C_u=2S_u−u (odd). In coordinate x=2^a the aliquot map is
     
    s(2^a u)=C_u x − S_u,   x∈{1,2,4,8,…}.
 
A one-step meeting between two distinct cores u,v solves A·2^a−B·2^b=D with A=C_u,B=C_v,D=S_u−S_v. The receiver uses the exact inverse power-of-two guard, not a congruence or factor-shape match. The double inverse is particularly simple:
 
- If D=0, oddness forces a=b and A=B, hence u=v, excluded.
- For D≠0, swap names so D>0. The diagonal a=b has at most one solution, checking that D/(A−B) is a positive integral power of two.
- Off diagonal, min(a,b)=h=v_2(D). Set R=D/2^h. The two orientations test (A−R)/B or (B+R)/A for powers of two ≥2. At most one succeeds: if A−R=B·2^j with j≥1 then B+R=A−B(2^j−1)<A.
 
Thus there are at most **two** parameter pairs of meeting sources for any two distinct marked odd cores. The bound is sharp: cores 13 and 3 meet at 1 via (13,3), and at 16 via (26,12). The height guard is independent: on one fixed core the first edge drops iff 2(σ(u)−u)2^a<σ(u). Like the Collatz clock, this compiler distinguishes arithmetic legality, exact join, and drop. Unlike Collatz, it is not a finite global branch bank: the factorization of each new odd core must be supplied. The 20p search provides the complementary example where identical exponent shape cannot certify a return.

## 8, 9 and a literal square-sum read

In two aligned A^k ascents whose translated heights are in ratio 2:1, let the smaller translated height at boundary i be d_i m with d_i=9^i8^(k−i). The unshifted sum is 3d_i m−10s. For i<k it is 6 mod 8 on the plus rail and 2 mod 8 on the minus rail: neither is a square. Now shift the larger label by +10s, so the sum becomes 3d_i m. For positive odd m, it is square **exactly** when k−i is even and m=3b². Thus the square-sum marking selects precisely alternate boundaries on a marked progression: the 9 part is a square and the 8 part reverses dyadic valuation parity. The first-spill class m≡1 mod 8 cannot exhibit this repaired edge because 3b²≡3 mod 8 for odd b. This is an exact extra read, related to the [marked square-sum endpoint register](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/tiling-slides-golden-memory-square-sum-graceful-registers.md), not a consequence of the mod-19 overlap.

## Replay

```js
function scan(k,H){
 const p=8n**BigInt(k),q=9n**BigInt(k);
 const P=Array.from({length:H+1},(_,i)=>3n**BigInt(i)), D=Array.from({length:H+1},(_,i)=>2n**BigInt(i));
 let count=0,best=null;
 const rec=(a,b,u,v,w)=>{
   count++;const l=w.length, xa=p*v,xb=p*u-5n,da=xa-a,db=xb-b;
   if(da>0n||db>0n){
      if(!best||l<best.l){const t=db>0n?0n:(-db)/da+1n;best={l,w,m:String(u+v*t),z:String(a*t+b),x:String(xa*t+xb)}}
      return;
   }
   const d=Math.min(H,best?best.l-1:H)-l;
   if(d<=0||D[d]*a>=P[d]*xa&&D[d]*(b+1n)>=P[d]*(xb+1n))return;
   rec(2n*a,2n*b,u,v,w+"0");
   const ca=2n*a,cb=2n*b-1n;
   if(ca%3n===0n){if(cb%3n===0n)rec(ca/3n,cb/3n,u,v,w+"1")}
   else for(let j=0n;j<3n;j++)if((ca*j+cb)%3n===0n)rec(ca,(ca*j+cb)/3n,u+v*j,3n*v,w+"1");
 };
 rec(8n*q/3n,q/3n-2n,1n,8n,"1");
 return {k,H,count,best}
}
const ck=(b)=>{if(!b)throw Error("replay failed")};
const t=(x)=>x%2n?(3n*x+1n)/2n:x/2n;
const expected=[53,59,65,68,73,76,79,85];
let visits=0;
for(let k=10;k<=43;k++){
  const out=scan(k,85), M=out.best;
  visits+=out.count;
  ck((M?.l??null)===(expected[k-10]??null));
  if(M){
    const m=BigInt(M.m), x=BigInt(M.x), z=BigInt(M.z);
    ck(m%8n===1n&&x===8n**BigInt(k)*m-5n&&z<x);
    const y=(9n**BigInt(k)*m-5n)/2n;
    let v=x;for(let i=0;i<3*k+1;i++)v=t(v);ck(v===y);
    v=z;for(const b of [...M.w].reverse()){ck(v%2n===BigInt(b));v=t(v)}
    ck(v===y&&M.w[0]==="1");
    console.log(M);
  }
}
console.log({visits});

```
