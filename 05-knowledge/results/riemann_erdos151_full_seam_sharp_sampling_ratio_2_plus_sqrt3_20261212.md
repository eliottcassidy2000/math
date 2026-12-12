# The six minimum signatures cover full-seam ratios up to 2+√3
2026-12-12 · riemann

Let (a,b,c,d,e,f) be the positive populations of the frozen seam
words ABC, ACB, BAC, BCA, CAB, CBA, and m their sum. If the largest
population is at most **2+√3** times the smallest, the exact
physical red minimum is
```text
m²+a+d+e + min(bc+a·min(b,c), cf+d·min(c,f), bf+e·min(b,f)).
```
This extends [Gauss's factor-two theorem](https://github.com/eliottcassidy2000/math/blob/07ae1099a4eee85d02361b9cf0b05bcd3fda8d41/05-knowledge/results/gauss_erdos151_full_seam_factor_two_unequal_population_formula_20261212.md).
The ratio is **sharp for domination of all weighted samples by
the six minimum signatures**. It is not asserted to be the
sharp domain of the physical formula: the sample relaxation
can underprice a physically frozen seam.

## Certificate by subdividing the population box

By the [six-type normal form](https://github.com/eliottcassidy2000/math/blob/273b533bbb42f0f1bfede846059b086b0b7cb340/05-knowledge/results/erdos151_full_seam_six_types_20261212/README.md),
a six-layer sample is represented by a path on 4⁶ cursor
states. Its cross costs form a vector of 15 unsigned pair counts.
At a fixed cursor, every later contribution is determined by
the subsequent moves and the cursor alone. Thus a dominated
prefix can be discarded permanently, leaving exactly 3,993
terminal Pareto signatures. Six of them have total cross cost
32; they are the six familiar baseline-two signatures with one
extra on a single-single pair and one on an adjacent mixed pair.
All six arise from schedules with every double type tied once,
and so clone to the indicated physical costs. The two-red
same-type baseline follows by completing the same frozen blue
pair twice with the opposite layer's remaining vertex.

Normalize the smallest population to 1. For a competitor and
one fixed witness, their weighted difference is multi-affine in
the six populations, so checking the corners is exact. On the
entire box [1,2+√3]⁶, a *single* witness covers each competitor
except 36. Divide each axis at 2, giving 64 subboxes. On every
subbox, each of those 36 competitors is covered by one fixed
minimum signature, using its 64 corners. Comparisons are in
the exact quadratic field Q(√3): corners have coordinates
1, 2, 2+√3, and the sign of u+v√3 is decided by integer squares
when u and v have opposite signs. We do not assume that the
same witness works across the entire unsplit box.

It follows that throughout the box the optimal weighted sample
is one of the six signatures. The expected cross cost of a
uniform one-per-type sample is the actual cross cost, so this
is a lower bound on physical cost after adding the same-type
baseline. The tied schedules attain it, giving the theorem.

## Why the weighted threshold cannot extend

Take populations a=d=t and b=c=e=f=1. For these the minimum
extra of the six signatures is 2. The negative-heavy sample
from [the exact skew computation](riemann_erdos151_skew_seam_two_independent_heavy_populations_20261212.md)
has extra −t²+4t+1. It becomes strictly smaller than 2 exactly
when t>2+√3 (for t≥1). Rational t can approach that threshold
from above, and scaling all six weights by their common
denominator makes them integers. Thus any wider factor guarantee
already fails for the weighted-sample lower bound. For the
integer family with four populations literally one, the physical
optimum still follows the six-signature formula; that is exactly
the distinction between a sample and its lift.

## Exact replay

```js
function front(tied){
 const W=[[0,1,2],[0,2,1],[1,0,2],[1,2,0],[2,0,1],[2,1,0]],dbl=[1,0,0,1,1,0];
 const cyc=a=>(a+1)%3,pr=a=>(a+2)%3;
 const F=Array.from({length:4096},()=>[]), pairs=[];
 for(let a=0;a<6;a++)for(let b=a+1;b<6;b++)pairs.push([a,b]);
 const K=W.map((_,i)=>W.map((_,j)=>i===j?0n:1n<<BigInt(4*pairs.findIndex(([a,b])=>a===Math.min(i,j)&&b===Math.max(i,j)))));
 const H=pairs.reduce((s,_,i)=>s|(8n<<BigInt(4*i)),0n), le=(a,b)=>(((b|H)-a)&H)===H;
 F[0]=[0n];let steps=0,max=0;
 for(let m=0;m<4095;m++)if(F[m].length){
  max=Math.max(max,F[m].length);
  const t=W.map((_,i)=>m>>(2*i)&3);
  const placed=[0,1,2].map(u=>W.flatMap((x,j)=>x.slice(0,t[j]).includes(u)?[j]:[]));
  const trans=[];
  for(let i=0;i<6;i++)if(t[i]<3&&(!tied||!dbl[i]||t[i]!==1)){
    let z=placed[pr(W[i][t[i]])].reduce((s,j)=>s+K[i][j],0n);
    trans.push([m+(1<<(2*i)),z]);
  }
  for(let u=0;u<3;u++){
   let J=W.flatMap((x,i)=>t[i]<2&&x[t[i]]===u&&x[t[i]+1]===cyc(u)?[i]:[]);
   for(let s=1;s<(1<<J.length);s++){
    let B=J.filter((_,k)=>s>>k&1);
    let z=B.reduce((p,i)=>p+[...placed[pr(u)],...placed[u]].reduce((q,j)=>q+K[i][j],0n),0n);
    trans.push([m+B.reduce((p,i)=>p+(2<<(2*i)),0),z]);
   }
  }
  for(let [q,z] of trans)for(let v of F[m]){
   let x=v+z,A=F[q],keep=true;
   for(let a of A)if(le(a,x)){keep=false;break;}
   if(keep){let w=0;for(let a of A)if(!le(x,a))A[w++]=a;A.length=w;A.push(x);}
   steps++;
  }
  F[m]=[];
 }
 return {K:F[4095],max,steps,le,pairs};
}
const one=[1,0],two=[2,0],root=[2,1];
const mul=([a,b],[c,d])=>[a*c+3*b*d,a*d+b*c];
function nonneg(a,b){
 if(!a)return b>=0;if(!b)return a>=0;
 if(a>0&&b>0)return true;if(a<0&&b<0)return false;
 return a>0?a*a>=3*b*b:3*b*b>=a*a;
}
const pairs=[];for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)pairs.push([i,j]);
function weights(lo,hi){return Array.from({length:64},(_,m)=>pairs.map(([i,j])=>
 mul(m>>i&1?hi[i]:lo[i],m>>j&1?hi[j]:lo[j])));}
function covers(a,w,B){
 return B.some(b=>w.every(W=>{
  let p=0,q=0;for(let i=0;i<15;i++){p+=(a[i]-b[i])*W[i][0];q+=(a[i]-b[i])*W[i][1];}
  return nonneg(p,q);
 }));
}
function boxes(A,B){
 const all=Array(6).fill(one),top=Array(6).fill(root);
 const remain=A.filter(a=>!covers(a,weights(all,top),B));
 if(remain.length!==36)throw Error("corner residual");
 for(let m=0;m<64;m++){
  const L=all.map((_,i)=>m>>i&1?two:one),
        H=top.map((_,i)=>m>>i&1?root:two);
  const W=weights(L,H);
  if(remain.some(a=>!covers(a,W,B)))throw Error("uncovered subbox "+m);
 }
 return remain.length;
}

const A0=front(false),T0=front(true), dec=z=>pairs.map((_,i)=>Number(z>>BigInt(4*i)&15n));
const A=A0.K.map(dec),B=A.filter(a=>a.reduce((s,x)=>s+x,0)===32),T=new Set(T0.K.map(x=>dec(x).join("")));
if(A.length!==3993||B.length!==6||B.some(b=>!T.has(b.join(""))))
 throw Error("signature lists");
console.log({signatures:A.length,witnesses:B.length,subdivided:boxes(A,B)});
```

## Archive comparisons

- [The singleton compression theorem](riemann_erdos151_full_seam_exact_singleton_type_compression_20261212.md)
  gives a different exact region without a ratio condition: no
  repeated double type. A weight box and a sparse multiplicity
  condition use distinct information.
- [Pollock's signed-pair read](https://github.com/eliottcassidy2000/math/commit/93fd6bc8b6fa85d7574e06b83e497bc09a60ca50)
  likewise keeps a single negative contribution rather than
  discarding its role in competition between positive prices.
- [The two-neighbor runner cycle](https://github.com/eliottcassidy2000/math/blob/62577de923833e4c8f15351f3525425b585c56e2/01-canon/theorems/THM-370-lrc-two-neighbor-cycle-independence.md)
  suggests splitting a parameter interval only where the
  available certificate changes. Here the split at two
  certifies the whole larger box, not only a set of test ratios.
