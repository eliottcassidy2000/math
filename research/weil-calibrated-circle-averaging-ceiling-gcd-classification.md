# Exact separation cost at the calibrated-circle averaging ceiling

In the [surplus-reference model](https://github.com/eliottcassidy2000/math/blob/527bca2550e9a3d14da04b7e0b2950d85a59da38/research/tournament-clock-calibrated-noise-extra-references.md), let the physical circumference be 2a and let k surviving agreements be required among N anchors. Write l=k−1 and 1≤l<N. The geometric objective is g=min(L_k/2,D_l) with universal ceiling **a l/N**, where D_l reads the l-th nearest other anchor from the physical antipode. The independent [six-anchor extension](https://github.com/eliottcassidy2000/math/blob/fc24eeafbc6a414859f1e016c73cb356fee47944/research/dark-circle-six-anchors-four-agreements-exact.md) treats N a multiple of 2l with l odd. Below we price a minimum anchor separation *within the forced periodic family*. The endpoint test independently reproduces [Euclid's gcd classification](https://github.com/eliottcassidy2000/abstract-structures/blob/737ef50e48dff592df7d428345278d3323eb160f/abstract-concepts/calibrated-circle-short-arc-ceiling-gcd-attainment.md).

Let d=gcd(N,l), m=N/d, q=l/d, and P=2a/m.

| Condition | Averaging ceiling |
|---|---|
| N and k opposite parity | Attained by a distinct bank. |
| N and k same parity, d>1 | Supremum, not attained by a distinct bank. |
| N and k same parity, d=1 | Strictly above the supremum. |

More precisely, any bank at the ceiling is periodic in its gaps with period d, hence repeats one quotient bank on a circle of length P, m times. If m+q is even, every distinct bank of this periodic form attains it. If m+q is odd, it attains it **exactly** when the quotient anchor set is preserved by its half-period translation. In particular, in the opposite-parity case the regular polygon is not always the only optimum: at N=12,k=9, use a quotient with four anchors at phases 0,1/12,1/2,7/12 of P and repeat it three times. This quotient is nonregular but half-turn invariant.

## Proof

Every l-gap span is at least 2g, and averaging makes all those spans equal to 2al/N at the ceiling. Subtract adjacent spans to obtain l-periodicity in the gap sequence, which together with N-periodicity gives d-periodicity, even with labelled coincident anchors in a limit. Conversely a d-periodic period fixes the arc side of the ceiling.

For a reference at x, the open antipodal interval at the candidate ceiling has endpoints
```
x + a − qP/2,   x + a + qP/2 .
```
It has length qP. The reference x itself is outside it because g<a, so its membership test concerns only other anchors. In a periodic layout it contains exactly l labelled anchors if neither endpoint is anchored. If its left endpoint is anchored with multiplicity h, it contains l−h: take the half-open interval of q full periods, then remove the included endpoint. Therefore D_l≥qP/2 holds exactly when each x's left endpoint is anchored. Its phase in the quotient is x+(m−q)P/2 modulo P. When m+q is even this is automatic; when odd it is the half-turn condition. For labelled collisions it is a condition on the **support** of the quotient bank, not on equality of multiplicities at the paired points.

If N and k have the same parity, N and l have opposite parity, so d is odd and m+q is odd. No finite distinct odd quotient set is invariant under a fixed-point-free half-turn. If d≥3, put one nonempty cluster at each of two antipodal quotient sites, using any positive split of the d labels. At the coincident limit the support meets the exact endpoint test. Separate the labels by small displacements within the same quotient. Since finite order statistics of distances are continuous, the objective approaches the ceiling. This covers, for instance, N=9,k=7: d=3, but l=6 does not divide N. If d=1, even the coincident limit has one uniformly spaced label per period and cannot meet the endpoint test. The objective is continuous on the compact closure with labelled coincidences, so there is a strict deficit. The [rational layout solver](https://github.com/eliottcassidy2000/math/blob/7017fef3ebbc98a2a5c2b1cca126edd7b0040be7/research/weil-calibrated-circle-rational-layout-solver-and-three-agreement-law.md) also gives a universal quantitative deficit of at least **a/(2N²)** in this coprime case: in units of a the supremum has denominator at most 2N, and differs from l/N.

For opposite parity, N and l have the same parity. If d is odd, m+q is even. If m+q is odd, d must be even and the regular quotient already has half-turn symmetry. This also describes **every** distinct maximizer. On the other hand, for the odd-d unattained case all limiting quotient supports consist of antipodal pairs, and may have different positive label multiplicities at the two members of a pair. This is a geometric limit for fixed banks' leading rounding constants, not a uniform statement about noise-dependent collapsing banks.

## Exact price of a minimum spacing within the periodic family

Assume m+q odd and d≥3 odd. Restrict the bank to repeat a d-anchor quotient, and require consecutive anchors to have distance at least δ, for 0<δ≤P/d. Then the exact optimal value is
```
g_periodic(δ) = qP/2 − δ/2.
```
No conclusion here excludes a better **nonperiodic** bank at a prescribed positive δ.

To see the formula, shorten the open antipodal interval by η at each end from its ceiling length qP. For η<P/2 this removes an arc of radius η around the single endpoint phase in the quotient (the two cut pieces lie at opposite ends of the q full periods). The interval loses at least one anchor exactly when that phase is within η of a quotient anchor. Thus the deficit for a periodic bank is the largest, over its anchors, of the distance from each quotient antipode to the nearest quotient anchor. This holds up to and including η=P/2 by continuity, also if q=1. If this largest distance were <δ/2, each anchor would have a unique approximate antipodal partner, since two possible partners would be less than δ apart. The relation is symmetric and has no self partner, so it would partition the odd number d into pairs. This proves the lower bound δ/2 on the deficit.

It is attained. Set d=2h+1 and Δ=P−dδ≥0. Take quotient anchors
```
x_i = iδ                 for 0 ≤ i ≤ h,
x_i = iδ + Δ/2           for h+1 ≤ i ≤ 2h.
```
The two connecting gaps are δ+Δ/2 and all other gaps are δ. Every anchor has a partner in the opposite group whose index differs by h or h+1: for a left endpoint i=0 choose h+1; for 1≤i≤h choose i+h; each right index j can choose j−h. For these cross-group pairs the physical difference differs from P/2 by exactly δ/2, because the extra Δ/2 cancels against the same contribution to the half-period. The construction therefore meets the bound for every feasible δ, even at the regular maximum δ=P/d. At N=9,k=7 it reads g=2a/3−δ/2 within the three-anchor repeat.

Integer-coordinate replay checks the construction directly from the order statistic, without using its proof to calculate D_l:

```js
function check(m,q,d,P,delta) {
 if(m*P%2||P%2||delta*d>P||delta%2)throw Error("integer input");
 const half=(d-1)/2,X=[];
 for(let j=0;j<m;j++)for(let i=0;i<d;i++)
   X.push(j*P+i*delta+(i>half?(P-d*delta)/2:0));
 const C=m*P,N=m*d,l=q*d;
 const u=X.map((x,i)=>i===N-1?C-x:X[i+1]-x);
 if(Math.min(...u)!==delta)throw Error("minimum separation");
 let D=Infinity;
 for(let j=0;j<N;j++){
  const A=X.filter((_,i)=>i!==j).map(x=>Math.abs(Math.abs(x-X[j])-C/2)).sort((a,b)=>a-b);
  D=Math.min(D,A[l-1]);
 }
 if(D!==q*P/2-delta/2)throw Error("wrong radius");
}
for(const d of [3,5,7,9,11])for(let m=2;m<=8;m++)for(let q=1;q<m;q++)if((m+q)%2)for(const delta of [2,4,6,8])for(const extra of [0,2,8,20])check(m,q,d,d*delta+extra,delta);
```

## Breaking periodicity can halve the separation penalty

Normalize a=1 and use N=10,k=6. For any 0<δ≤1/10, take the cyclic gaps
```
A, δ, A, δ, δ, A, 2δ, A, δ, δ,    A = 1/2 − 7δ/4 .
```
The sum is two and the minimum is δ. The shortest five-gap span is 2A+3δ=1−δ/2, so the arc bound gives g≤1/2−δ/4. For the reverse inequality, use forward left cut indices
`2,3,4,6,6,7,8,10,11,12` from the [exact cut formulation](https://github.com/eliottcassidy2000/math/blob/7017fef3ebbc98a2a5c2b1cca126edd7b0040be7/research/weil-calibrated-circle-rational-layout-solver-and-three-agreement-law.md). Substitution checks the two endpoint inequalities at δ=0 and δ=1/10, hence at every intermediate δ by linearity. This yields **g=1/2−δ/4**, strictly better than the periodic optimum **1/2−δ/2**. In physical units put back a and scale the restriction to δ≤a/10. A small exact rational optimization with the additional linear gap constraints identifies 19/40 as the global best at δ=a/10; the examples here do not claim the globally best slope at every δ.

The [period versus residue card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/period-vs-cokernel/archive-notes.md) singles out the primitive period d, not just a convenient l-period. The [physical-address card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/same-address-descent/archive-notes.md) suggests keeping the physical antipode until after projection. The [exact versus noisy card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/exact-vs-noisy-traces/archive-notes.md) separates endpoint attainment, collision limits, and finite-noise decoding.

Exact optimization at the nonperiodic test point: the gap edges now contribute the rational constant −1/10, so the simple-cycle candidate denominators divide 10 times some integer at most 2N.

```js
function design(N,k,dn,dd){
const l=k-1;
function make(from,to,C,S){
 const qf=Math.floor(from/N),qt=Math.floor(to/N);
 return [from%N,to%N,C+2*(qf-qt),S];
}
const basic=[];
for(let i=0;i<N;i++){
 basic.push(make(i+1,i,0,0),make(i+l,i,0,2));
}
function fair(p,q){const debit=dn*q;p*=dd;q*=dd;
const E=basic.slice(), picks=[];
function feasible(){
 const d=new Int32Array(N);
 for(let t=0;t<N;t++){
  let change=false;
  for(let h=0;h<E.length;h++){const [i,j,A,B]=E[h];const c=d[i]+A*q-B*p-(h<2*N&&h%2===0?debit:0);if(c<d[j]){change=true;d[j]=c;}}
  if(!change)return [...d].map(y=>y-d[0]);
 }
 return null;
}
if(!feasible())return null;
function dfs(i,prev,first){
 if(i===N){const y=feasible();return y?{y,picks:picks.slice()}:null;}
 const last=i?Math.min(i+N-1,first+N):N-1;
 for(let j=Math.max(i,prev);j<=last;j++){
   E.push(make(i,j,1,1),make(Math.min(i+N,j+l),i,-1,1));picks.push(j);
   if(feasible()){const hit=dfs(i+1,j,i?first:j);if(hit)return hit;}
   E.length-=2;picks.pop();
 }
 return null;
}
return dfs(0,0,0);
}
const fractions=[];
for(let j=1;j<=2*N;j++){const q=j*dd;for(let p=0;p<=q;p++)if(p*N<=l*q)fractions.push([p,q]);}
fractions.sort((a,b)=>a[0]*b[1]-a[1]*b[0]);
const cand=fractions.filter((x,i)=>!i||x[0]*fractions[i-1][1]!==x[1]*fractions[i-1][0]);
let L=0,R=cand.length;
while(L+1<R){const M=(L+R)>>1,[p,q]=cand[M];if(fair(p,q))L=M;else R=M;}
const [p,q]=cand[L],answer=fair(p,q);if(!answer)throw Error("no layout");
return {N,k,p,q,answer,candidateAbove:cand[R]??null};
}
const r=design(10,6,1,10);
if(r.p*40!==r.q*19)throw Error("wrong separated optimum");
```
