# Erdős #7: 33-prime exclusion when the 3- and 5-towers are shallow

**Status: PROVED restricted exclusion with an exact integer certificate.**
Let Q be the least common multiple of a hypothetical finite covering
system with distinct odd moduli greater than one. If v₃(Q)≤2 and
v₅(Q)≤1, then Q has at least 32 distinct prime factors ≥7. With
[the known necessity 45|Q](https://arxiv.org/html/2611.15110v1#S1),
this means at least **34** distinct prime factors in this restricted
case. Exponents at every prime ≥7 are unrestricted. This does not
resolve [Erdős #7](https://conjectures.io/problems/erdos7-erdos-7)
because larger 3- or 5-adic exponents are not excluded.

## Normalize the seed without losing a covering

Add the modulus 5 if absent. Arrange that both 3 and 9 are present
with the 9-class outside the 3-class: add whichever is missing
with an appropriate residue. If both occur and the 9-class is
inside the 3-class, replace its residue by an outside one. This
last operation only removes points already covered by the 3-class.
These operations preserve distinctness and coverage and introduce
no primes ≥7. The only remaining moduli on the seed 9×5 are optional
15 and 45. Its survivor mask S is one of the 169 masks in the
[exact real hinge envelope](erdos7_nine_by_five_exact_hinge_erdos_20261210.md).

## Later-prime loss

Start the distortion process with the uniform probability on S,
and then use uniform reference measures at the primes ≥7, in
increasing order. The seed rules have zero mass. At prime p let
δ_p∈[0,1/2] and c_p=1/(1−δ_p). By
[Dai–Li–Li–Yi, Lemmas 2.1 and 2.4 and Corollary 2.2](https://arxiv.org/html/2611.15110v1#S2),
later steps preserve previous marginals and the p-stage loss is
c_p times the expected hinge at δ_p of the uniform covered fraction.
For a cover, the sum of the later losses is at least one.

Freeze any seed point. The variables used by the remaining-prime
comparison have independent laws P(T_q≥e)=c_q/q^e for e≥1 and
q<p, q≥7. The conditional probability bounds required by
[Dai–Li–Li–Yi, Theorem 2.6](https://arxiv.org/html/2611.15110v1#Thmtheorem2.6)
hold on each seed point: every extension at q has conditional
density at most c_q relative to uniform, and later extensions
preserve the marginals. Apply that convex comparison to the union
bound in the p-fiber, with the seed point frozen. Exchange the
expectation over the independent comparison exponents with the
uniform average over S. For each fixed exponent vector, a seed tier
can contribute at most

    Z = V/(p−1),   V = ∏_{7≤q<p} (1+T_q).

Indeed each previous-prime divisor of ∏q^{T_q} gives at most one
modulus per p-exponent in that tier, contributing p^(−e); there
are V such divisors. Thus within any tier the total weight is at most
Z, distributed over possible seed-cylinder labels. Convexity takes
the bound at one cylinder per tier. The exact equal-cap hinge
envelope H on S therefore bounds the p-loss by

    c_p E[ Z H(δ_p/Z) ].

The same comparison random variables are used across seed points;
this argument does not claim that the seed and the actual distorted
remaining-prime distributions are independent. It also does not
assume that the extremizing mask or placement can be the same at
every stage.

For fixed schedules indexed by place, replacing any ordered prime
by a smaller one can only increase this bound: earlier exponents
become stochastically larger, while at the current stage Z increases.
The map Z ↦ max E_S[(ZL−δ)_+] is nondecreasing. Hence to exclude
at most 31 later primes it suffices to bound the sum on the first
31 primes ≥7. A shorter prime list is bounded by the corresponding
prefix; every summand is nonnegative.

## Integer tail accounting and replay

With δ=h/1000 use the exact masses P(T_p=0)=1−c_p/p and
P(T_p=e)=c_p(p−1)/p^(e+1) for e≥1. The program stores exact
probability numerators for paths with exponents ≤8 and V≤100000;
mass outside that region is not discarded. From the full first
moment ∏(1+c_q/(q−1)) subtract the kept first moment, and charge
the missing first moment at c_p H(0)/(p−1). This is valid since
H decreases on nonnegative arguments and H(0)=42/17. The kept
piece is evaluated as the maximum of the affine pieces of H,
with no floating point. Each stage is rounded **up** to a
multiple of 10^(−10).

The last row is [139, "72227058", "9956175352"]. The cumulative
upper bound is **0.9956175352 < 1**, giving the contradiction.
Run in Node.js:

```js
const P=[7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109,113,127,131,137,139];
const d=[325,300,325,300,325,350,300,400,350,400,375,350,450,425,400,375,450,450,425,425,475,500,475,475,450,450,500,500,500,500,500];
const E=8, M=100000, W=10n**10n;
const lines=[[42n,17n,16n],[39n,14n,16n],[23n,6n,16n],
 [20n,5n,17n],[14n,3n,17n],[6n,1n,17n]];
let V=new Map([[1,1n]]), D=1n, A=1n, B=1n, sum=0n;
const rows=[];
for(let i=0;i<P.length;i++){
 const p=BigInt(P[i]), h=BigInt(d[i]), c=1000n-h;
 let kept=0n, score=0n;
 for(const [j,prob] of V){
  const x=BigInt(j);kept+=x*prob;
  let top=0n;
  for(const [a,b,u] of lines){
   const l=u*(1000n*a*x-b*h*(p-1n));
   if(l>top)top=l;
  }
  score+=prob*top;
 }
 const missing=A*D-kept*B;
 if(missing<0n)throw Error('tail');
 const num=score*B+672000n*missing;
 const den=D*B*272n*c*(p-1n);
 const up=(W*num+den-1n)/den;
 sum+=up;rows.push([P[i],up.toString(),sum.toString()]);
 const N=new Map();
 const w=[(c*p-1000n)*p**BigInt(E)];
 for(let e=1;e<=E;e++)w.push(1000n*(p-1n)*p**BigInt(E-e));
 for(const [j,v] of V)for(let e=0;e<=E;e++){
  const y=j*(e+1);
  if(y<=M)N.set(y,(N.get(y)??0n)+v*w[e]);
 }
 V=N; D*=c*p**BigInt(E+1);
 A*=c*(p-1n)+1000n; B*=c*(p-1n);
}
if(sum>=W)throw Error('over budget');
if(sum!==9956175352n)throw Error('unexpected total');
console.log(rows.at(-1));
```

The conditional statement leaves two different routes open:
remove the depth restriction at 3 or 5, or find a subunit
infinite-prime sum on this shallow seed. The present certificate
does neither.
