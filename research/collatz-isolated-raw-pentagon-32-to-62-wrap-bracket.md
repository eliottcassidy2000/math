# A calibrated isolated pentagon at 62 wraps, and exclusion through 31

There is a **one-cell-per-edge, raw-calibrated five-cycle at 62 wraps** on either signed distance-12 merger rail, on infinite progressions and in a common square-root-sized crop. The baseline history at each vertex is fixed once and for all; no per-edge calibration cell or extra row complement is needed after removing the known parity of the product. Extending the earlier exact finite exclusion gives **32 ≤ minimum wrap cap ≤ 62** for sufficiently large orders. This is the isolated five-cycle, not a full Petersen bank or a fault-tolerant decoder.

## Build the raw baseline while closing the cycle

Use the [half-integral phase](https://github.com/eliottcassidy2000/math/blob/f9d4b61e3643e3cd8e35a4277b32a5b8630f39bf/research/collatz-petersen-half-integral-phase-160-wrap-and-sixteen-raw-reads.md) with coefficients in cyclic order
```
A = [22,27,57,72,42]
L = [1188,1026,1368,504,924].
```
The row indexed by i uses slope L_i/2 with respect to N=UV, and joins vertices i,i+1 cyclically. Its **multiple** of the endpoint lcm matters: for example 1188 is twice lcm(22,27), whereas 1026 is six times lcm(27,57). The multiple sets the parity baseline; purity alone would let one choose the smallest multiple. All L_i are even, and among the five coefficients only the intended two divide L_i.

Use r=297 and h=1843 on plus, and r=1227 and h=1229 on minus. With Y=684 and any sufficiently large positive integer T, take U=3072 Y T+h, V=3072 T+1. Put d_i=(a_i h−2r) mod 3072 and m_i=(a_i UV−d_i)/2. The d profiles are [16,15,9,6,12] and [8,9,15,18,12], so every lower order is r modulo 1536, and each endpoint slope hits strictly inside its 12-wide strip. Read the five distinct cells (U,(L_i/2)V). The largest coordinate R satisfies R²/min(m_i)→1368/22<63.

To get the raw incidence word, mark vertex 3 with the **upper** order as its baseline, and the other four vertices with their **lower** orders. At either incident endpoint, the raw quotients on the two rival tables differ by one; at outsiders they agree. The floors floor(L_i/a_j) are even at all outsiders; for the two incident sites their parity is the fixed bit telling whether that vertex uses its upper order as baseline. Thus every marked baseline bit is exactly zero. The rival bit is one precisely at the two queried endpoints. This proves the baseline calibrates globally with one fixed flag per scale and no edge-dependent normalization beyond the known product parity. The arithmetic uses actual merger orders, not just freely chosen odd moduli.

## Exclusion at cap 31

Run the centered enumerator in the [original pentagon lower-bound note](https://github.com/eliottcassidy2000/math/blob/93a95d2d13092d5a8350636e3149ef62d67aeebe/research/collatz-isolated-five-cycle-fourteen-wraps-raw-gap.md) at W=31. It returns 121094 centered rooted cycles before strip checks and no calibrated cycle. Independently extend the [exceptional affine closure replay](https://github.com/eliottcassidy2000/math/blob/8e771d6ca0ccc5d711b327aa54bc7f212651f3bb/research/collatz-five-cycle-raw-exceptional-veto-at-27.md): replace W=30 by W=31 and its concluding expected count 55468 by 95972. All 95972 exceptional rooted affine sequences fail the raw-bits scan on both rails. The two families cover the asymptotic test, which already relaxes integrality of products, so the exclusion also holds for literal cells. The upper witness above is independent of this finite exclusion and does not prove exactness of 62.

## Exact physical replay

```js
const A=[22,27,57,72,42],L=[1188,1026,1368,504,924],Y=684n;
const flags=Array(5).fill(-1),row=[];
for(let i=0;i<5;i++){
 const j=(i+1)%5,z=L[i],q=A.map(a=>Math.floor(z/a)&1),c=q[(i+2)%5];
 if(A.some((a,k)=>(z%a===0)!==(k===i||k===j)))throw Error("support");
 if([2,3,4].some(k=>q[(i+k)%5]!==c))throw Error("baseline");
 for(const k of [i,j]){if(flags[k]!==-1&&flags[k]!== (q[k]^c))throw Error("flag");flags[k]=q[k]^c;}row.push(c);
}
for(const [r,h] of [[297n,1843n],[1227n,1229n]]){
 const T=1000n,U=3072n*Y*T+h,V=3072n*T+1n,M=U*V,R=U>Y*V?U:Y*V;
 const d=A.map(a=>(BigInt(a)*h-2n*r)%3072n),m=A.map((a,i)=>(BigInt(a)*M-d[i])/2n);
 if(d.some(x=>x<=0n||x>=24n)||m.some(x=>x%1536n!==r)||R*R>=63n*m[0]||R>=m[0])throw Error("phase");
 for(let i=0;i<5;i++)for(let j=0;j<5;j++)for(let f=0;f<2;f++){
  const p=BigInt(L[i]/2)*M, n=m[j]+12n*BigInt(flags[j]^f);
  const raw=Number((p/n)&1n)^row[i], want=f&&[i,(i+1)%5].includes(j);
  if(raw!==Number(want))throw Error("raw");
 }
 console.log(String(r),d.map(Number),flags,row);
}
```
