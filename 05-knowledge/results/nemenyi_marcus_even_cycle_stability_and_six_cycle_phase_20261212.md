# Stability at the alternating Marcus extremizers

**Proved.** In the nearest-neighbor Gram family on an even cycle
n=2h≥6, near equality in the sharp bound per(A)≥2^h per(G) forces
closeness to one of the two alternating words, uniformly in n.
The normalized excess equals the total squared coefficient leakage
to first order, with coefficient one. The six-cycle has a sharp
phase-sensitive correction at order leakage^(3/2); for n≥8 the correction is O(leakage²).

The base sharp bound and equality cases are
[Cauchy's even-cycle theorem](https://github.com/eliottcassidy2000/math/blob/2c43f712bd00aae1bd6ca7bf3353e07edfbc16fd/05-knowledge/results/cauchy_marcus_even_cycle_sharp_permanent_factor_20261212.md),
following the [odd-cycle result](https://github.com/eliottcassidy2000/math/blob/999dd61f628e515fc47257cc5325783a6a445c67/05-knowledge/results/nemenyi_marcus_block_permanent_odd_cycle_occupations_20261212.md).
[Lagrange independently obtained the fixed-length first-order stability](https://github.com/eliottcassidy2000/math/blob/851c36b7c985a7799cc847a4a07bd6da8bc2bdb9/05-knowledge/results/lagrange_marcus_even_cycle_sharp_parity_factorization_20261212.md).
This note adds a uniform inverse estimate, an explicit quadratic remainder
after retaining the phases, and the sharp six-cycle coefficient.
The square is excluded: it has non-pure phase-canceling extremizers.

## 1. A global inverse estimate

In block i the two columns are e_i and
a_i e_(i+1)+b_i e_(i−1). Normalize |a_i|²+|b_i|²=1, assuming this
column is nonzero. The normalized ratio
R=per(A)/(2^h per(G)) is unchanged by this normalization.
View the choice word s as independent bits with probability |a_i|²
of choosing right. Write V for the total probability of the two
alternating words. Then

    R ≥ 2/(1+V).

Indeed each nonalternating, nonconstant word has at most h−1
double-occupied edges, so its packet norm weight is at most 2^(h−1).
The two constant choices merge; their merged weight is at most twice
the sum of their individual squared coefficients, also at most
2^(h−1) times that sum. The alternating weight is 2^h. Thus
g=per(G)/2^h≤(1+V)/2. For the physical norm Cauchy's argument gives
f=per(A)/2^(2h)≥1. Their quotient is R.

More explicitly, let x≥y be the probabilities of the two alternating
words, and choose the heavier as reference. Let δ be the sum of the
individual probabilities of making a choice contrary to that reference.
When V>0,

    y ≤ 2(1−V)^2 / [ V (2^n−2)^2 ],
    δ ≤ −log x,  where x=V−y.

Every complementary pair of words has the same absolute-square product
xy (including the case xy=0). Pairing the words outside the two
alternating choices gives 1−V≥(2^n−2)√(xy); now x≥V/2.
The second bound follows by taking logs in the formula for x as a
product of 1−d_i, with d_i the contrary-choice probabilities.
In particular R≤1+ε implies 1−V≤2ε/(1+ε), so the same alternating
reference describes all coordinates with δ=O(ε), with absolute
constants independent of n.

## 2. First-order excess and the phase term

Partition the vertices into parity classes P and Q. Put
δ_B=Σ_{i in B} d_i and

    X_B = (product_{i in B} a_i) conjugate(product_{i in B} b_i).

Uniformly for n≥6 and δ≤1/8, one has the explicit bound

    |R − [1+δ+2 Re(X_P+X_Q)]| ≤ 7 δ².              (★)

For n≥8, |X_B|≤(δ_B/h)^(h/2)=O(δ_B²) uniformly, and hence
R=1+δ+O(δ²). For n=6, the least possible normalized ratio at
fixed small δ has expansion

    1+δ − (2/3^(3/2)) δ^(3/2) + O(δ²).

This coefficient is sharp: put equal leakage δ/3 on the three
vertices of one parity and zero on the other, and choose one phase
so that the product of all-right coefficients of the leaky group
is opposite the product of all-left coefficients.

**Packet estimate.** Let K be the number of contrary choices. Then
P(K≥2)≤δ²/2 and |P(K=1)−δ|≤δ², by the second factorial moment.
The reference word has weight one in g; every one-flip word has
weight exactly 1/2, since a single flip removes one double edge
from the alternating packet. All other normalized weights are in
[0,1]. The only additional interference is
2^(1−h) Re(X_P X_Q), with absolute value ≤δ²: by AM–GM,
|X_B|≤(δ_B/h)^(h/2), and h≥3, δ≤1/8.
Consequently

    g = 1−δ/2+e,  |e|≤2δ².

**Physical estimate.** The parity-class contribution to f is
f_B=E[(3/2)^J]+2 Re(X_B), where J counts right-to-left changes in the
step-two cyclic word of that class. The alternating reference is
constant within a class, so J=0 there and J=1 with exactly one
contrary choice. If K_B counts contrary choices in the class,
then J≤K_B. The error from at least two contrary choices is at most

    E[(3/2)^K_B 1_{K_B≥2}]
      ≤ (9/8) δ_B² exp(δ_B/2),

by expanding the second weighted factorial moment for independent
Bernoulli variables. Together with the one-flip probability estimate,
this gives
f_B=1+δ_B/2+2 Re(X_B)+e_B with |e_B|≤2δ_B².
In this range |f_B−1|≤2δ_B. Multiplying the two factors yields
f=1+δ/2+Z+E with Z=2 Re(X_P+X_Q), |E|≤2δ², and |Z|≤δ.
The numerator of R−(1+δ+Z), over denominator g, is
E+(δ/2)(δ+Z)−(1+δ+Z)e. Its absolute value is ≤(11/2)δ²,
and g≥1−δ/2−2δ²≥29/32. This proves (★).

For the six-cycle, |X_P|+|X_Q|≤(δ/3)^(3/2) by convexity.
In the stated family each nonzero factor of |X_B| is
sqrt((δ/3)(1−δ/3)), attaining the same leading coefficient
with a negative phase. This proves both sides of the claimed
six-cycle minimum. These statements concern the exact complex
Gram family, not a real-only or entrywise-nonnegative inequality.

## Replay

The code checks the global packet bound and the local rational
remainder using Gaussian-integer coefficients before normalization.
154 families in the stated leakage range passed, including
4 direct comparisons against full and packet Gram permanents.

```js
console.log((function() {
const Z=[0n,0n], O=[1n,0n];
const add=([a,b],[c,d])=>[a+c,b+d];
const mul=([a,b],[c,d])=>[a*c-b*d,a*d+b*c];
const bar=([a,b])=>[a,-b];
const nz=a=>a[0]!==0n||a[1]!==0n;
const abs2=a=>mul(a,bar(a))[0];
const fac=n=>{let p=1n;for(let i=2;i<=n;i++)p*=BigInt(i);return p;};
const gram=(v,w)=>v.reduce((s,x,i)=>add(s,mul(bar(x),w[i])),Z);
function per(A){
 const n=A.length, N=1<<n, dp=Array(N).fill(Z), pop=new Uint8Array(N);dp[0]=O;
 for(let mask=1;mask<N;mask++)pop[mask]=pop[mask>>1]+(mask&1);
 for(let mask=0;mask<N-1;mask++){
  if(!nz(dp[mask]))continue;
  for(let t=(N-1)^mask;t;t&=t-1){
   const b=t&-t,j=31-Math.clz32(b);
   dp[mask|b]=add(dp[mask|b],mul(dp[mask],A[pop[mask]][j]));
  }
 }
 return dp[N-1];
}
const norm=a=>mul(a,bar(a))[0];
const index=(i,n)=>(i+n)%n;
let seed=3909911;
const rnd=()=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return BigInt((seed>>>12)%5-2);};
const product=(x)=>x.reduce(mul,O);
function side(co){
 const h=co.length, N=(1<<h)-1,U=product(co.map(p=>p[0])),V=product(co.map(p=>p[1]));
 let F=(2n**BigInt(h))*norm(add(U,V));
 for(let k=1;k<N;k++){
  let J=0;const z=co.map((p,i)=>{const r=(k>>i)&1,l=(k>>((i+1)%h))&1;J+=r*(1-l);return p[r?0:1];});
  F+=(2n**BigInt(h-J))*(3n**BigInt(J))*norm(product(z));
 }
 return F;
}
let checked=0,gramChecks=0;const rows={};
const choose=c=>c.reduce((s,p)=>s*(norm(p[0])+norm(p[1])),1n);
const blockPhase=c=>mul(product(c.map(p=>p[0])),bar(product(c.map(p=>p[1]))))[0];
for(const n of [6,8,10,12])for(let test=0;test<40;test++){
 const h=n/2,N=(1<<n)-1, co=Array.from({length:n},(_,i)=>{
  const m=BigInt(9+n+(test%7)), a=i===0&&test%2?[-m,0n]:[m,0n];
  const b=(test%5===0&&i%2)?Z:test===1?O:[rnd(),rnd()];
  return i%2?[b,a]:[a,b];
 });
 const cP=co.filter((_,i)=>i%2===0),cQ=co.filter((_,i)=>i%2===1);
 const xp=choose(cP),xq=choose(cQ),X=xp*xq;
 const [ar,br]=[product(co.map(p=>p[0])),product(co.map(p=>p[1]))];
 let G=2n*mul(ar,bar(br))[0],V=0n;
 for(let mask=0;mask<=N;mask++){
  const bits=co.map((_,i)=>(mask>>i)&1);
  const D=bits.reduce((s,t,i)=>s+t*(1-bits[(i+1)%n]),0);
  const w=norm(product(co.map((p,i)=>p[bits[i]?0:1])));
  G+=(2n**BigInt(D))*w;if(D===h)V+=w;
 }
 const A=side(cP)*side(cQ), target=(2n**BigInt(h))*G;
 if((2n**BigInt(h-1))*(X+V)<G||A<(2n**BigInt(n))*X)
  throw Error("global bounds");
 const delta=co.reduce((s,p,i)=>s+norm(p[i%2?0:1])*(X/(norm(p[0])+norm(p[1]))),0n);
 const phase=2n*(blockPhase(cP)*xq+blockPhase(cQ)*xp);
 if(8n*delta>X)continue;
 const ab=v=>v<0n?-v:v;
 if(ab(A*X-target*(X+delta+phase))*X>7n*delta*delta*target)
  throw Error("uniform remainder");
 checked++;
 if(test<2&&n<=8){
   const unit=i=>Array.from({length:n},(_,j)=>i===j?O:Z),vs=[],gs=[];
   for(let i=0;i<n;i++){
    const [a,b]=co[i],r=(i+1)%n,l=(i+n-1)%n;
    vs.push(unit(i),unit(i).map((_,j)=>j===r?a:j===l?b:Z));
    gs.push(unit(i).map((_,j)=>j===i?a:j===l?b:Z));
   }
   if(per(vs.map(v=>vs.map(w=>gram(v,w))))[0]!==A
     ||per(gs.map(v=>gs.map(w=>gram(v,w))))[0]!==G)throw Error("DP");
   gramChecks++;
 }
 rows[n]=(rows[n]??0)+1;
}
return {checked,gramChecks,rows};
})());
```
