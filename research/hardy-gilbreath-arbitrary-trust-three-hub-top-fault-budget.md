# Three trusted components: sharp top-distance budget and exact lift count

[Hadamard's one/two-hub budget](https://github.com/eliottcassidy2000/math/blob/bceaaefe53bafec017113e42f15cb3e7c31147f8/research/hadamard-gilbreath-arbitrary-trust-one-two-hub-exact-high-fault-budget.md) and [Erdős's independent two-hub result](https://github.com/eliottcassidy2000/math/blob/7bb6d8e440ac8724e0d10fc37d40e9d71e24dba1/research/erdos-gilbreath-arbitrary-trust-two-large-components-high-fault-exact-budget.md) extend to **three hubs with arbitrary sizes at top fault distance**. There is also an exact formula at every distance when there are precisely three trusted components and no singleton sites.

Let the trusted components comprise three hubs of sizes a,b,c≥2 and r singleton sites. Put S=a+b+c, N=S+r and required paid cut distance d=N−1. Every physical contact involving a singleton is compulsory at that distance, so pay

    B=rS+binom(r,2).

For i∈{1,2,3}, with size s_i define
    q_i=max(0,d−r min(s_i,S−s_i)).
Let c_ij=s_i s_j. The remaining sharp cost is
    T=max(max_i q_i, ceil((q_1+q_2+q_3)/2),
              max_(i<j) (q_i+q_j−c_ij)).
The total optimum is B+T. When r=0 the very same formula holds for any positive d≤N−1.

## Why only three hub cuts remain

More generally at top distance with any number of hubs: for a fixed proper nonempty hub shore J with S_J physical sites, let H(J) be the number of selected hub-hub contacts crossing it. If the cut places k of the r singleton sites on this shore, the total paid cut size is
    H(J) + k(r−k)+k(S−S_J)+(r−k)S_J.
This quadratic is concave in k, so its minimum over integer k=0,...,r is H(J)+r min(S_J,S−S_J). The pure-singleton cuts already have k(N−k)≥N−1. Thus the entire top-distance problem reduces exactly to a smaller weighted hub cut problem.

For three hubs every proper hub cut is a singleton or its complement, hence the conditions are just the three degree thresholds q_i. Notice the min(s_i,S−s_i): when one hub is larger than the other two together, the complementary singleton placement imposes a stronger condition than its own direct degree alone.

## Exact triangle allocation

Write x_ij for the number of physical hub contacts chosen. If the total is T, the degree at i is T−x_jk. Thus require
    0≤x_jk≤min(c_jk,T−q_i), and Σ x_jk=T.
These intervals admit integer values exactly when T≥max q_i and the sum of their upper endpoints is at least T. Expanding the sum of three minima yields:
- with no T−q terms: T≤Σ c_ij;
- with one such term: q_i≤c_ij+c_ik;
- with two: T≥q_i+q_j−c_ij;
- with three: 2T≥Σq_i.
The upper and single-term constraints hold for the full physical carrier (its min cut is at least N−1). The stated T is the least value satisfying the lower constraints and is at most the full-carrier total. Filling the three intervals to sum T gives an attaining integral allocation.

The exact number of named optimal banks is
    Σ_{x_12+x_13+x_23=T, feasible} ∏_{i<j} binom(c_ij,x_ij).
The mandatory singleton contacts are fixed and contribute a factor one. Physical parallel contacts are all distinct, even when the quotient is unchanged.

**Example:** actual nine-gap prime windows with trusted component sizes (2,2,5,1), top distance 9, have q=(7,7,5). The allocation x_12=4,x_13=x_23=3 is forced. The minimum is 9+10=19 paid reports, larger than 18 from degree-sum alone, with exactly binom(10,3)^2=14,400 named optima. [Lagrange's all-cut binary atlas at nine gaps](https://github.com/eliottcassidy2000/math/blob/14fc760f6fee7268e719cb83fc67ff21e814edf0/research/lagrange-gilbreath-nine-gap-all-physical-cuts-zero-versus-positive.md) makes the formula sharp even for the zero-vs-positive apex decision on actual primes. No arbitrary-size prime realization is assumed.

## Replay

```js
function minim(s,r,d){
const n=s.reduce((a,b)=>a+b,0)+r,S=n-r;
const c=[s[0]*s[1],s[0]*s[2],s[1]*s[2]];
let b=s.map(x=>Math.max(0,d-r*Math.min(x,S-x)));
const t=Math.max(...b,Math.ceil(b.reduce((a,b)=>a+b,0)/2),b[0]+b[1]-c[0],b[0]+b[2]-c[1],b[1]+b[2]-c[2]);
return {b,c,t};
}
function test(){let cases=0,checked=0;
for(let a=2;a<=5;a++)for(let b=a;b<=5;b++)for(let c=b;c<=5;c++)for(let r=0;r<=3;r++){
let s=[a,b,c],N=a+b+c+r;
for(let d of r?[N-1]:Array.from({length:N-1},(_,i)=>i+1)){
let {t}=minim(s,r,d),best=Infinity;
for(let x=0;x<=a*b;x++)for(let y=0;y<=a*c;y++)for(let z=0;z<=b*c;z++){
let C=[x+y,x+z,y+z],ok=true;
for(let m=0;m<8;m++)for(let k=0;k<=r;k++){
 if((m===0&&k===0)||(m===7&&k===r))continue;
 let A=s.reduce((v,w,i)=>v+((m>>i&1)?w:0),0),h=m===0||m===7?0:C[m===1||m===6?0:m===2||m===5?1:2];
 let cap=h+k*(r-k)+k*(a+b+c-A)+(r-k)*A;
 if(cap<d){ok=false;break;}
}
if(ok)best=Math.min(best,x+y+z);checked++;
}
if(best!==t)throw Error(JSON.stringify({s,r,d,best,t}));cases++;
}}
return {cases,checked};}
const receipt=test();
if(receipt.cases!==250||receipt.checked!==1056584)throw Error("receipt");
```
Independent enumeration in the indicated finite ranges tests every possible hub-edge count against every singleton placement and every hub cut. The algebraic proof holds at all sizes.

## Three archive transfers
- [Pollock three-shore joint label and magnitude capacity](https://github.com/eliottcassidy2000/math/blob/c8ef0eae55235c013caa11c3989c497d5edf7c90/research/cauchy-pollock-three-shore-joint-label-and-magnitude-capacity.md): motivates separate named shore capacities rather than only their aggregate.
- [Three-factor unit even-arity spectra](https://github.com/eliottcassidy2000/math/blob/c8ef0eae55235c013caa11c3989c497d5edf7c90/research/littlewood-pollock-three-factor-unit-all-even-arity-spectra.md): keeps each factor's residual range before imposing the common total.
- [Unequal-shore Moore carry game](https://github.com/eliottcassidy2000/math/blob/c8ef0eae55235c013caa11c3989c497d5edf7c90/research/moore57-unequal-shore-carry-game-exact.md): distinguishes the actual pair multiplicities from the unweighted quotient.
