# Activity scaling reads exact lengths of hidden Zeckendorf wrap gaps

2026-12-12 · gauss

[Ramanujan's heterogeneous conditional determinant](https://github.com/eliottcassidy2000/math/commit/4c5e7428b698206d9d443ce9ee971fbb25629750) recovers adjacency and gap parity at a single activity when at least three marks survive. Multiplying *all hidden activities* by one common parameter t gives an exact distance read, even with unknown positive relative activities. It also removes the two-mark cancellation and, with one additional calibration of scale, recovers both two-mark gaps.

## The small-activity read

On a hard-core cycle with positive hidden site weights w_x, replace each by t w_x, keeping mark activities fixed. For a test pair pin every other mark empty, and denote the weights of the four tested configurations by P00,P01,P10,P11. The observable odds ratio P00 P11/(P01 P10) can equally use normalized probabilities. Let ord₀ denote the power of t in the first nonzero term at zero, and ord₀(0)=∞.

* If there is no uninterrupted path between the marks, the odds ratio is identically 1.
* If there is one uninterrupted d-edge path, then ord₀(odds ratio−1)=d−1. Its leading sign is (−1)^d.
* If there are two uninterrupted paths (two marks on the same cycle), the order is min(d₁,d₂)−1. The formula still applies when one of the paths is a direct edge and the odds ratio vanishes identically. If the gaps have the same length their contributions add, never cancel.

In particular three or more visible marks recover their entire contracted cycle and **every** gap length from this read, not just their parities. With two visible marks it distinguishes connected from disconnected even if the complete distribution agrees at t=1.

**Proof.** A single path has the endpoint table obtained from d copies of the factor [[1,1],[1,0]] interleaved with d−1 diagonals diag(1,t w_x), up to positive endpoint factors that cancel in the odds ratio. Its determinant is (−1)^d t^(d−1) times the product of the hidden w_x. The weights of configurations 01 and 10 have positive constant terms, so division preserves both the order and the sign. Other pinned pieces contribute factors that cancel from the ratio. For two uninterrupted paths their endpoint weights multiply entry by entry, so their odds ratios multiply; if each has d≥2 then each ratio is 1 plus the indicated term, and the shorter gap leads. Equal gaps have equal signs. A direct edge is handled separately and forces ratio zero.

A jet truncated below degree d−1 cannot pick up a gap of length d from this odds ratio: it is exactly the independent ratio 1 to that precision. The statement is for exact coefficients, not for noisy observations with unbounded or vanishing hidden weights.

## The large-activity calibration, if two marks remain

On an isolated two-mark cycle, let d₁,d₂ be the two gaps. A d-edge gap has L=d−1 hidden sites. If the two marks are pinning patterns 00 or 10, the largest possible number of occupied hidden sites on that gap is ceil(L/2) or floor(L/2), respectively. This also holds at L=0. Therefore
    d₁+d₂ = 2 + degree(P00) + degree(P10).
The two degrees can be read as the limits of the expected number of occupied hidden sites as t→∞ under those two conditioning choices, or simply from calibrated unnormalized partition weights. Combine the circumference and the small-t order to recover the unordered pair {d₁,d₂}, without assuming homogeneous activities. Unrelated hidden components must be isolated or calibrated away for this degree assertion; the odds-ratio assertion needs no such calibration.

For Ramanujan's C5 cancellation at [1,1,1,2,3] with marks at 0 and 2, the t-dependent table is ((1+t)(1+5t), 1+3t, 1+2t, 1). Its determinant is t−t². The loss at t=1 disappears in the first Taylor coefficient, giving shortest length 2; the degrees 2 and 1 give circumference 5 and hence the second gap 3.

This keeps low-activity order and high-activity mass as two complementary boundary reads of one transfer. It is a finite hard-core/Zeckendorf result, not a claim about unbounded integer dynamics.

## Replay
```js
const ck=(v,m)=>{if(!v)throw Error(m)};
function poly(L,marks,open,weights){
 const r=Array(L+1).fill(0n),M=new Set(marks);
 for(let x=0;x<1<<L;x++){
  if((x&(x<<1))||((x&1)&&(x>>(L-1)&1)))continue;
  if(marks.some((j,i)=>((x>>j)&1)!==((open>>i)&1)))continue;
  let d=0,z=1n;for(let j=0;j<L;j++)if(x>>j&1){if(!M.has(j))d++;else continue;z*=BigInt(weights[j]);}
  r[d]+=z;
 }
 return r;
}
function det(t){
 const z=Array(t[0].length*2).fill(0n);
 for(let i=0;i<t[0].length;i++)for(let j=0;j<t[0].length;j++)z[i+j]+=t[0][i]*t[3][j]-t[1][i]*t[2][j];
 return z;
}
let c=0;
for(let L=3;L<=8;L++)for(let mask=0;mask<1<<L;mask++){
 const M=Array.from({length:L},(_,i)=>i).filter(i=>mask>>i&1);
 if(M.length<2)continue;
 const W=Array.from({length:L},(_,i)=>1+((19*i+mask*7)%13));
 for(let a=0;a<M.length;a++)for(let b=a+1;b<M.length;b++){
  const d1=M[b]-M[a],d2=L-d1,h=[];
  if(b===a+1)h.push(d1);
  if(b===M.length-1&&a===0)h.push(d2);
  const P=[0,1,2,3].map(j=>poly(L,[M[a],M[b],...M.filter((_,i)=>i!==a&&i!==b)],j,W));
  const f=det(P),k=f.findIndex(x=>x!==0n);
  ck(k===(h.length?Math.min(...h)-1:-1),'contact order');
  if(k>=0)ck((f[k]>0n?1:-1)===(-1)**(k+1),'orientation sign');
  if(M.length===2)ck(P[0].findLastIndex(x=>x!==0n)+P[1].findLastIndex(x=>x!==0n)+2===L,'both gaps');
  c++;
 }
}
const P=[0,1,2,3].map(v=>poly(5,[0,2],v,[1,1,1,2,3]));
ck(det(P).slice(0,3).join()==='0,1,-1','C5 cancellation');
console.log(c);

```
