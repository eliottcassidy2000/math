# Conductor traces shorten the Frobenius stopping test on abelian clocks

Let a finite abelian shift group have a p-primary part H of order p^k and exponent D=p^s>1. On its p-adic group ring let σ send each shift to its p-th power and fix coefficients. Split the tame group algebra into unramified factors O; σ acts as Frobenius φ on each O and as the p-power map on H. An exact seed on O[H] is zero or one H-rail carrying a nonzero residue scalar, as proved in the [abelian classification](https://github.com/eliottcassidy2000/math/blob/6e074cc49082e34b25cc010dd91184fe3c82865f/research/rule90_arbitrary_stencil_frobenius_lifts_abelian_group_rings_20261214.md) and [Weil's parallel proof](https://github.com/eliottcassidy2000/math/blob/221a223539d434f95a9263f57099981bb4595cf6/research/weil_rule90_frobenius_all_prime_group_clocks_and_finite_seed_barriers_20261214.md).

**New sufficient finite thresholds**, for an approximate solution of σ(U)=U^p mod p^r:
```
nonzero augmentation:   r ≥ k+2,
zero augmentation:      r ≥ D(k+1−s) + (D−p)/(p−1) + 1.
```
The nonzero branch is actually congruent to its exact lift modulo p^(r−k−1). Neither threshold is asserted sharp. These replace the uniform ungrouped zero bound D(k+1) by an order-sensitive trace bound; for a cyclic group at an odd prime the new zero exponent is D+(D−p)/(p−1)+1 rather than 2D. For C4×C2 at p=2 the zero bound is 11 rather than 16. At C8 it is 15, agreeing with [Parmenides's concurrent cyclic-binary improvement](https://github.com/eliottcassidy2000/math/blob/c1667d0bafa67d61fa07894d54c25e24958ab699/research/rule90_binary_clock_terminal_precision_ramified_trace_20261214.md). The present proof handles noncyclic abelian p-groups and uses the full cyclotomic different for arbitrary primes.

## A trace estimate with the correct denominator

Let L_t=Frac(O)(ζ_(p^t)) for t≥1. Its ramification index is e_t=(p−1)p^(t−1), by applying Eisenstein to Φ_(p^t)(1+X). The primitive derivative has valuation
```
v_p(Φ'_(p^t)(ζ)) = t−1/(p−1),
d_t = e_t t−p^(t−1)   in uniformizer units.
```
Indeed divide the derivative of X^(p^t)−1 by ζ^(p^(t−1))−1. For integral y with v_p(y)≥j/e_t, the trace lies in p^floor((j+d_t)/e_t) O. For a direct proof, write ℓ=floor((j+d_t)/e_t), so p^(−ℓ)y·Φ'(ζ) is integral. Every integral element is an integral polynomial in ζ by the Eisenstein power basis. If g is a polynomial of degree <e_t, trace of g(ζ)/Φ'(ζ) is the coefficient of degree e_t−1 in g, by Lagrange interpolation at the conjugate roots. This proves the inclusion. The standard torsion-monomial step below is the abelian case of [Higman's integral group-ring result](https://doi.org/10.1112/plms/s2-46.1.231); we give the needed Parseval proof as well.

## Evaluate at each character's actual order

Let ε be wild augmentation. The augmentation equation forces ε(U) congruent to its Teichmüller solution mod p^r (the next digit of φ(ε(U)) is invertible and the power is insensitive to that digit). At a character χ of exact order p^t, apply σ only t times. Evaluation gives
```
U(χ)^(p^t) ≡ φ^t(ε(U)) mod p^r.
```
Use trace-grouped inverse Fourier: before division by |H|=p^k, a conductor orbit contributes Tr_(L_t/K)(χ(g)^(-1)U(χ)), with K=Frac(O). The root of unity in this trace is a unit. The trivial orbit is just augmentation.

If augmentation is zero mod p, the value at χ has valuation at least r/p^t. Its trace therefore gains at least floor((ceil(e_t r/p^t)+d_t)/e_t), and we want this to be ≥k+1. The exact sufficient integer condition from this estimate is
```
r > p^t(k+1−t) + (p^t−p)/(p−1).
```
The right-hand side increases with t≤s: the forward difference is p^t(p−1)(k−t)≥0. The trivial orbit is divisible by p^r, already enough. At the stated zero bound, every coefficient is therefore zero mod p.

If augmentation is nonzero, normalize U by its exact Teichmüller unit to obtain V. For each order-p^t character choose the nearest p^t-th root ξ_χ to V(χ). The product of distances and the derivative of X^(p^t)−1 show v_p(V(χ)−ξ_χ)≥r−t: all other distances are no closer than the corresponding distances from ξ_χ by ultrametricity. At r≥k+2 these roots are unique (distinct roots have pairwise separation valuation at most 1), so the choices are Galois-equivariant. Their Fourier interpolant W differs from V on each orbit by a trace divisible by p^(r−1), since the different restores t−1/(p−1) of the lost t digits and the integer floor costs at most one. The trivial character chooses 1. Dividing by p^k gives V≡W mod p^(r−k−1), so W is integral over O and has augmentation one. Its coefficients are rational: Fourier numerators are in the global p-power cyclotomic field, and equivariance fixes them under the full Galois group because O is unramified. Their denominators divide p^k; p-integrality then makes them integers. All its complex Fourier values are roots of unity, so Parseval gives squared coefficient sum 1. The augmentation gives W=g for one shift g. Restoring the Teichmüller scalar proves the assertion.

## A lower bound and scope

On H of exponent p and size p^k, put N=Σ_(g∈H)g and U=N−p^k. This is a nonzero zero-augmentation seed modulo p. Its σ(U) is zero, and U²=−p^k U, hence U^p=(−p^k)^(p−1)U. This particular representative survives exactly through r=k(p−1). Thus even at fixed exponent p the precision can grow with rank. At large cyclic binary width, [Neményi's quarter-turn examples](https://github.com/eliottcassidy2000/math/blob/945d8143717bc251b118971169e9da7f8b6adfe8/research/nemenyi_rule90_frobenius_precision_exponential_lower_bound_20261214.md) give a stronger lower bound of order D, complementary to our upper test. These bounds are about existence of a lift of the seed, not preservation of all digits of a specific finite solution.

- [Sixth strict-transform wall](https://github.com/eliottcassidy2000/math/blob/c62a60d8e2dcd41b75cf52204339d08c6a7b6828/01-canon/theorems/THM-3239-universal-sixth-resonant-prs-strict-transform-wall-and-pell-atlas.md) is a dated candidate about removing known exceptional multiplicities before testing a new wall. Here the exact derivative valuation corrects the conductor-wise loss; no PRS theorem is needed.
- [Fourth-order Fano sectors](https://github.com/eliottcassidy2000/math/blob/b2254f93b5c956d3fe85078fea2a3d8c0802b90a/05-knowledge/results/session34_gauge_representations_20261023/FINITE_CODE_SPECTRAL_BRIDGE.md) split a matrix into marked Fourier sectors before estimating a gap. Here conductor groups, rather than an undifferentiated Fourier transform, determine the precision.
- [Cyclotomic reduction-kernel Voronoi cell](https://github.com/eliottcassidy2000/math/blob/0edba811a8702e47feeb11fc7cb1bb23b20dfcd3/05-knowledge/results/gauss_cyclotomic_ideal_voronoi_progression_free_20261211.md) uses the actual lattice for reduction. Here the trace-dual lattice, not the weakest scalar valuation, tells how a modular read descends to integral shift coefficients.

This extends the [ramified Frobenius atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/ramified-frobenius/README.md), not a proof of absolute shtuka or the prime wall. Replay checks the full trace-ideal step on the integral powers basis in 8,108 cases by exact Ramanujan sums. It is not an empirical substitute for the Fourier proof.

```js

function v(x,p){if(x===0n)return Infinity;let r=0,q=BigInt(p);while(x%q===0n){x/=q;r++;}return r;}
function trace(p,t,j,a){
 const D=p**t,H=D/p;let z=0n,b=1n;
 for(let i=0;i<=j;i++){
  const k=i+a;
  const c=k%D===0?D-H:k%H===0?-H:0;
  z+=((j-i)%2?-b:b)*BigInt(c);
  if(i<j)b=b*BigInt(j-i)/BigInt(i+1);
 }
 return z;
}
let checks=0;
for(const [p,t] of [[2,1],[2,2],[2,3],[2,4],[3,1],[3,2],[3,3],[5,1],[5,2],[7,1],[7,2]]){
 const e=(p-1)*p**(t-1),diff=t*e-p**(t-1);
 for(let j=0;j<=3*e;j++){
  let q=Infinity;
  for(let a=0;a<e;a++){q=Math.min(q,v(trace(p,t,j,a),p));checks++;}
  if(q!==Math.floor((j+diff)/e))throw Error(JSON.stringify({p,t,j,q}));
 }
}
function threshold(p,k,s){
 const r=p**s*(k+1-s)+(p**s-p)/(p-1)+1;
 const req=t=>{const e=(p-1)*p**(t-1);return Math.ceil(e*r/p**t)+t*e-p**(t-1)>=e*(k+1);};
 if(Array.from({length:s},(_,i)=>i+1).some(t=>!req(t)))throw Error("threshold");
 return {p,k,s,zero:r,unit:k+2,formerZero:p**s*(k+1)};
}
console.log(JSON.stringify({checks,thresholds:[[2,3,2],[2,3,3],[3,4,2],[5,5,3]].map(a=>threshold(...a))}));

```
