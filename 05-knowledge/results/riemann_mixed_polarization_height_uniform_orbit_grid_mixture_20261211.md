# Uniform height control on every mixed polarization orbit

The [primitive height model](kaczynski_absolute_shtuka_marked_short_direction_intensity_all_ranks_20261211.md) has strong typical estimates. Here the short-vector first moment extends to **every** mixed profile of the [full local orbit census](riemann_polarized_mixed_lagrangian_profile_recurrence_all_depths_20261211.md), with no loss in the number of primes or depth. More precisely it is a positive, exactly normalized mixture of ordinary grid point counts. The argument does not require explicit enumeration of the polarization profiles.

Let m=2r. Fix a modulus d and, independently at each p^e||d, a symplectic orbit of self-annihilating submodules H_p of (Z/p^e)^m. Choose uniformly in each orbit, and let Λ be the inverse image of their CRT product in Z^m. Its index is d^r. Let A_m(R) count nonzero integer vectors of Euclidean norm at most R.

## Positive divisibility expansion

The full symplectic group over Z/p^e is transitive on every shell of vectors of content j, for 0≤j≤e, using a symplectic frame for a primitive lift after the common p^j is removed. Here content e is the zero vector. Write q_j for the probability that such a vector belongs to H_p. Equivalently q_j is the fraction of the shell in any fixed representative of the orbit. In particular q_e=1. The sequence is nondecreasing: apply one fixed random group element to the test vectors p^j e_1 for all j, and use closure of H_p under multiplication by p. Set β_{p,0}=q_0 and β_{p,j}=q_j−q_(j−1) for positive j. Then membership probability for any fixed integer x is
```
P(x in Λ) = Σ_(h|d, h|content(x)) β_h,
β_h = ∏_(p^e||d) β_{p,v_p(h)} ≥ 0.
```
Averaging locally over a uniform vector gives Σ_j β_{p,j}p^(−m j)=p^(−er) exactly: the left side is the expectation of the divisibility indicators, the right is the fraction of the module occupied by H_p. CRT gives Σ_(h|d) β_h h^(−m)=d^(−r).

Consequently, with w_h=d^r β_h/h^m (a probability distribution on divisors of d), the exact finite-radius formula is
```
E # {0 != x in Λ : ||x|| ≤ t sqrt(d)}
  = Σ_(h|d) β_h A_m(t sqrt(d)/h)
  = t^m Σ_(h|d) w_h · A_m(t sqrt(d)/h) / (t sqrt(d)/h)^m.
```
No squarefree or large-prime limit is involved. In particular A_m(R)=0 for R<1 and A_m(R)≤(3R)^m otherwise, so P(λ_1(Λ)≤t sqrt(d))≤3^m t^m, uniformly in the chosen profile. This avoids an Euler-product loss: the divisibility increments, rather than the full probabilities on exact-content shells, normalize to density exactly.

## Primal and dual scale

Self-annihilation gives the Euclidean dual Λ^*=d^(−1)JΛ up to an irrelevant sign, since the integral symplectic pairing has modulus d and J is orthogonal. [Banaszczyk's transference estimates](https://link.springer.com/content/pdf/10.1007/BF02574039.pdf) bound λ_m(Λ)λ_1(Λ^*) by a dimension-only constant, hence P(λ_m(Λ)>T sqrt(d))≪_r T^(−m). Thus every mixed orbit, not just the primitive one, has a large proportion of states with all minima on the expected scale.

The exact mixture still distinguishes profiles. For d=4, r=2, the mean number of Euclidean unit vectors in Λ is 2/5 for the primitive orbit, 4/15 for the mixed orbit, and 0 at the balanced singleton. At the singleton Λ=2Z^4, all the grid weight is on h=2. In rank two (r=1), the mixed profile at p^e is a scalar p^a times a primitive profile at depth e−2a. Over CRT the normalized real lattice therefore has exactly the same distribution as the normalized primitive lattice at residual conductor ∏p^(e−2a); no asymptotic primitive law should be applied if that conductor stays bounded.

This is a per-orbit typical statement for full local transport. It does not say every sheet is short, does not apply to an arbitrarily restricted monodromy subgroup, and does not construct an absolute shtuka. Higher moments would also need exact dependence among directions, not just the positive one-vector identity.

## Replay

Enumerate exact-content shells and ball counts independently in seven local profiles, with six radius checks each. Rational identities are tested with integer numerators.

```js
console.log((function(){
let rows=[];

for(const [p,e,exp] of [[2,2,[0,0,2,2]],[2,2,[0,1,2,1]],[2,2,[1,1,1,1]],
 [2,3,[0,1,3,2]],[3,2,[0,1,2,1]],[3,3,[1,2]],[5,2,[0,2]]]){
 const d=p**e,m=exp.length,N=d**m,S=Array(e+1).fill(0),C=S.slice();
 for(let x=0;x<N;x++){
  let v=x,j=e,yes=true;
  for(const b of exp){
   let u=v%d;v=Math.floor(v/d);yes&&=u%(p**b)===0;
   let a=0;while(a<e&&u%p===0){u/=p;a++;}j=Math.min(j,a);
  }
  S[j]++;C[j]+=+yes;
 }
 const ss=S.map(BigInt),den=ss.reduce((a,b)=>a*b,1n);
 const q=C.map((x,j)=>BigInt(x)*(den/ss[j])),beta=q.map((x,j)=>x-(q[j-1]??0n));
 if(beta.some(x=>x<0n)||beta.reduce((u,b,j)=>u+b*BigInt(p)**BigInt(m*(e-j)),0n)!==den*BigInt(d)**BigInt(m/2))throw Error("mass");
 const A=(R)=>{
  if(R<1)return 0;let z=0;
  function walk(i,s){if(i===m){z+=+(s!==0);return;}const B=Math.floor(Math.sqrt(R*R-s));for(let x=-B;x<=B;x++)walk(i+1,s+x*x);}
  walk(0,0);return z;
 };
 for(const R of [.5,1,2,4,8,11]){
  const direct=q.reduce((u,b,j)=>u+b*BigInt(A(R/p**j)-(j<e?A(R/p**(j+1)):0)),0n);
  const mix=beta.reduce((u,b,j)=>u+b*BigInt(A(R/p**j)),0n);
  if(direct!==mix)throw Error("mixture");
 }
 rows.push([p,e,exp,"six exact radius checks"]);
}
return rows;
})());
```
