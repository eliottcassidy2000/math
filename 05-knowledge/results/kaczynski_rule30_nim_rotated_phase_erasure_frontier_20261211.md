# Exact row-erasure frontier for phase banks in the width-eight Rule 30–Nim read

[Relative rotations](rule30_nim_width8_relative_rotations_all_horizons_20261211.md) repair all positive horizons except 6, 13 and 14. [Gauss's unrotated deletion budgets](gauss_rule30_nim_horizon_erasure_budget_and_single_hole_20261211.md) ask how many distinct read rows can be erased without breaking exact joint uniformity. Combining the two gives an exact phase-budget frontier.

Use cyclic width eight. A phase bank installs **every** nonzero Nim weight at each selected relative phase. All rows are independent uniform starting words; the old read is unrotated, and the new read at horizon h is rotated before field multiplication. Erasures are fixed without looking at row values. The relevant horizons are the 52 repairable representatives from 1 through 55, repeated with preperiod 16 and period 40. For a single installed phase set that must work across all these horizons:

| number of phases | maximum guaranteed erasures | one optimal phase set |
|---:|---:|:---|
| 1 | impossible even with none | — |
| 2 | 7 | 0,5 |
| 3 | 15 | 0,5,7 |
| 4 | 15 | 0,2,3,5 |
| 5 | 23 | 0,2,3,5,7 |
| 6 | 23 | 0,1,2,3,5,6 |
| 7 | 31 | all phases except 1, or all except 4 |
| 8 | 31 | all |

In particular two entire phase banks suffice without erasures, and the seventh phase achieves the maximum robustness without buying the eighth. The extrema are among full-weight phase banks, not among arbitrary partly filled banks.

## The exact count and the first breaking deletion

Let W_h(a,b) be the one-row integer Walsh table and L_w the transpose of multiplication by w. Normalizing b≠0 to 1 is legal for every full-weight phase bank: simultaneous dual scalar multiplication only permutes weights within the same phase, even though rotation and scalar multiplication need not commute. For each normalized a, count zero Walsh factors by phase,

    z_h(a,r) = #{w ≠ 0 : W_h(L_w a, rho^(−r) L_w 1)=0}.

The exact breaking deletion count for phase set P is min_a sum_(r in P) z_h(a,r). The old-only axis is automatic. A mode survives precisely when every type that kills it has been deleted. This proves both directions of the erasure threshold, and permits the whole frontier to be computed without installing or deleting actual boards.

For all eight phases the exact breaking counts at h=1,...,55 are:

    1376,751,278,176,136,0,128,64,173,64,
    136,72,0,0,64,64,160,173,32,154,
    56,176,165,48,64,60,159,168,32,167,
    64,152,171,64,64,64,156,164,64,167,
    64,152,170,64,64,64,177,167,40,158,
    64,144,177,64,64.

Thus the all-horizon first failure requires 32 deletions and can occur only at h=19 or h=29. In both cases the sole normalized minimizer is a=1 (a diagonal joint mask). The per-phase zero-count profiles at these two minimizers are respectively (0,0,8,0,0,8,8,8) and (8,0,0,8,0,0,8,8). Their translates are disjoint as *families of deletion sets*, since their phase counts differ. Within either family each translated deletion set has size 32, so its stabilizer under simultaneous multiplication is trivial: every stabilizer orbit on phase–weight types is free and its size would divide both 32 and 255. Hence exactly 510 sets of 32 deleted types break the full bank somewhere, each at exactly one representative horizon, leaving exactly one diagonal Walsh mode. The marginals remain uniform. This differs from the unrotated h=29 vulnerability, whose surviving ray is not diagonal.

The h=49 diagonal profile is (0,8,0,8,8,8,0,8). To retain breaking count at least 32 simultaneously, h=19 and h=29 force all of phases {0,2,3,5,6,7}. Horizon 49 then forces one of 1 or 4. The exact census proves that both choices suffice and gives the remaining entries of the table.

## Standalone exact replay

Layout conventions match the relative-rotation note. Sum over the 255 nonzero weights for b=1, then over phase masks; no floating-point operation is used.

```js
const N=256,p=new Uint8Array(N);
for(let x=1;x<N;x++)p[x]=p[x>>1]^(x&1);
function mul(a,b,n=8){
 if(n===1)return a&b;
 const h=n>>1,m=(1<<h)-1,A=a&m,B=a>>h,C=b&m,D=b>>h,z=mul(B,D,h);
 return (mul(A,C,h)^mul(1<<(h-1),z,h))|((mul(A,D,h)^mul(B,C,h)^z)<<h);
}
const T=Array.from({length:N},(_,w)=>Uint8Array.from({length:N},(_,a)=>{
 let v=0;for(let i=0;i<8;i++)v|=p[mul(w,1<<i)&a]<<i;return v;
}));
const rot=(x,r)=>((x>>r)|(x<<(8-r)))&255;
const step=x=>rot(x,7)^(x|rot(x,1));
function walsh(f){
 return Array.from({length:N},(_,b)=>{
  const a=Int16Array.from(f,x=>p[x&b]?-1:1);
  for(let s=1;s<N;s<<=1)for(let j=0;j<N;j+=2*s)
   for(let i=j;i<j+s;i++){const u=a[i],v=a[i+s];a[i]=u+v;a[i+s]=u-v;}
  return a;
 });
}
let f=Array.from({length:N},(_,i)=>i);
const all=[],D=new Uint16Array(256).fill(2041),critical=new Map();
for(let h=1;h<=55;h++){
 f=f.map(step);
 const W=walsh(f), mins=new Uint16Array(256).fill(2041), C=new Uint16Array(8);
 const V=new Uint16Array(256), want=[];
 for(let a=0;a<N;a++){
  C.fill(0);
  for(let w=1;w<N;w++){const b=T[w][1],x=T[w][a];
   for(let r=0;r<8;r++)C[r]+=+(W[rot(b,r)][x]===0);}
  for(let m=1;m<N;m++){
   const u=m&-m;V[m]=V[m^u]+C[31-Math.clz32(u)];mins[m]=Math.min(mins[m],V[m]);
  }
  if(V[255]===32)want.push([a,...C]);
 }
 if(want.length)critical.set(h,want);
 all.push(mins[255]);
 if(![6,13,14].includes(h))for(let m=1;m<N;m++)D[m]=Math.min(D[m],mins[m]);
}
const best=Array(9).fill(0),opt=[];
for(let m=1;m<256;m++){
 const k=m.toString(2).replaceAll("0","").length;
 best[k]=Math.max(best[k],D[m]);
 if(k===7&&D[m]===32)opt.push(m);
}
if(String(best)!=="0,0,8,16,16,24,24,32,32"||String(opt)!=="239,253"||
   String(all)!=="1376,751,278,176,136,0,128,64,173,64,136,72,0,0,64,64,160,173,32,154,56,176,165,48,64,60,159,168,32,167,64,152,171,64,64,64,156,164,64,167,64,152,170,64,64,64,177,167,40,158,64,144,177,64,64"||
   JSON.stringify([...critical])!==JSON.stringify([[19,[[1,0,0,8,0,0,8,8,8]]],[29,[[1,8,0,0,8,0,0,8,8]]]]))
 throw Error("phase/erasure replay mismatch");
```
