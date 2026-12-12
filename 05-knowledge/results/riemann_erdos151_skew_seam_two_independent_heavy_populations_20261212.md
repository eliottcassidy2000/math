# Exact sampling gap with two independently heavy full-seam populations
2026-12-12 · riemann

Take a full ternary seam with a copies of ABC, b of BCA, and
one each of ACB, BAC, CAB, CBA, where a,b≥1. Put s=min(a,b)
and d=|a−b|. The two large words each have two red diagonal
edges. The exact physical optimum is
```text
                      (a+b)² + 9(a+b) + 19.
```
The optimal weighted one-layer-per-type lower bound has the same
baseline (a+b)²+9(a+b)+17 but replaces the physical excess 2 by
```text
min(2, 1+2a+2b−ab)             if d=0,
min(2, 2+4s−ab)               if 1≤d≤3,
min(2, 5−max(a,b)+5s−ab)      if d≥4.
```
In particular on the highly skew slice b=1 this bound loses
2a−8 as soon as a≥5. So even **one** heavily repeated double
type is enough for sampling to fail. The diagonal a=b recovers
[Kaczynski’s exact formula](https://github.com/eliottcassidy2000/math/blob/d9cb46a74e5178c80afdc65316ac2769fcfead5d/05-knowledge/results/kaczynski_erdos151_skew_full_seam_sampling_gap_exact_20261212.md).

## Actual optimum: the same schedule tolerates unequal weights

The physical excess is at least two whenever all six types are
present, by the negative-pair surcharge and six-layer minimum
in Kaczynski's result. His schedule also works with a,b
independent; keep the tied blocks exactly as before:
```text
CAB:C, CBA:C, BAC:B, BCA:B, CBA:B,
{ABC:AB, CAB:AB},
ACB:A, BAC:A, CBA:A,
{BCA:CA},
ABC:C, ACB:C, BAC:C,
ACB:B.
```
The ordered nonzero costs are 3(a+1), 6, b(a+b+6),
(a+2)(a+b+3), a+b+4 (the grouped A and C singleton costs
have been summed). Adding them gives precisely the displayed
optimum, with no requirement that a=b.

## Why the relaxation has three regimes

The [six-type scheduling rule](https://github.com/eliottcassidy2000/math/blob/273b533bbb42f0f1bfede846059b086b0b7cb340/05-knowledge/results/erdos151_full_seam_six_types_20261212/README.md)
applies to the sample with arbitrary positive cross weights.
We therefore scan the 4⁶ cursor states once keeping the
coordinatewise Pareto frontier of *15 pair counts*, instead of
evaluating candidate ratios. If two prefixes reach the same
cursor state, future pair contributions depend only on that
state; dropping a dominated prefix cannot lose a Pareto optimum.

There are 3,993 terminal pair vectors. Subtract 2 per pair to
get excess counts, then collect the coefficients of
1,a,b,ab. This gives 384 distinct coefficient tuples and a
27-element coefficient frontier. In either half with a≥b
(after optional coordinate exchange), the three named
polynomials cover their gap regions. They agree at gap 3
where applicable, and each is attained by a sample vector.
The inequality proof checks these exact tuples on integer
regions, **not** a numerical grid extrapolation:

- For fixed d=0,1,2,3 and s≥5, expand the difference from the
  proposed nonconstant bound in forward differences at s=5.
  The constant, first and second differences are nonnegative.
  For s<5 check the minimum with 2 directly.
- For d≥4 and s≥5, expand at (s,d)=(5,4) in binomial forward
  differences. There are only terms 1, s−5, binom(s−5,2),
  d−4, and (s−5)(d−4); their coefficients are nonnegative.
  At s<5 the difference is affine in d, with nonnegative
  value at 4 and nonnegative slope.

Both coordinate orders are checked explicitly. Thus there
are no unsampled integer ratios. The loss appears because
a saving on one sampled pair of doubled layers cannot
be imposed independently across repeated layers.

## Replay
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
const R=front(false);
if(R.K.length!==3993)throw Error("pair frontier");
const S=new Map;
for(let z of R.K){
 let v=[0,0,0,0];
 for(let i=0;i<15;i++){
   const [a,b]=R.pairs[i],e=Number(z>>BigInt(4*i)&15n)-2;
   const j=a===0&&b===3?3:a===0||b===0?1:a===3||b===3?2:0;
   v[j]+=e;
 }
 S.set(v.join(),v);
}
const U=[...S.values()],A=U.filter(p=>!U.some(q=>p!==q&&q.every((z,i)=>z<=p[i])));
if(S.size!==384||A.length!==27)throw Error("coefficient frontier");
const L=[2,0,0,0], G0=[1,2,2,-1],G1=[2,0,4,-1],G2=[5,-1,5,-1];
const f=(p,s,d)=>p[0]+p[1]*(s+d)+p[2]*s+p[3]*s*(s+d);
const swap=p=>[p[0],p[2],p[1],p[3]];
for(const p of [L,G0,G1,G2,swap(G1),swap(G2)])
 if(!S.has(p.join()))throw Error("not attained");
const ok=v=>{if(v.some(z=>z<0))throw Error(JSON.stringify(v));};
for(const p0 of A)for(const p of [p0,swap(p0)]){
 for(let d=0;d<4;d++){
  const g=d===0?G0:G1,q=s=>f(p,s,d)-f(g,s,d);
  ok([q(5),q(6)-q(5),q(7)-2*q(6)+q(5)]);
  for(let s=1;s<5;s++)ok([f(p,s,d)-Math.min(2,f(g,s,d))]);
 }
 const q=(s,d)=>f(p,s,d)-f(G2,s,d);
 ok([q(5,4),q(6,4)-q(5,4),q(7,4)-2*q(6,4)+q(5,4),
     q(5,5)-q(5,4),q(6,5)-q(6,4)-q(5,5)+q(5,4)]);
 for(let s=1;s<5;s++)ok([q(s,4),q(s,5)-q(s,4)]);
}
console.log(R.K.length,S.size,A.length);
```

Three comparisons: [exact singleton compression](riemann_erdos151_full_seam_exact_singleton_type_compression_20261212.md)
explains why the analogous loss does not come from singleton
multiplicities; [signed Pollock pair correlations](https://github.com/eliottcassidy2000/math/commit/93fd6bc8b6fa85d7574e06b83e497bc09a60ca50)
motivate keeping the negative pair coordinate; and
[the 23/24/25 seam expansion](riemann_erdos151_k5_seam_holonomy_pentagon_states_20261212.md)
is another setting where exact local records do not determine
the joint lift after changing the carrier.
