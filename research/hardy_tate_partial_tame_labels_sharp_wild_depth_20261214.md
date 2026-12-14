# Partial tame root labels buy an exact number of wild digits

[Euler's pointwise read](https://github.com/eliottcassidy2000/abstract-structures/commit/a695b0e858daf100575491720d6e748fe29eb587), [Hadamard and Cauchy's unmarked classification](https://github.com/eliottcassidy2000/math/commit/f62c551c128bcfbc70692235769b10541d7b0b8a), and [Littlewood's finite partial-label criterion](https://github.com/eliottcassidy2000/math/commit/50f51e0aced6ee54adfffec6b7e2a71001d2080c) concern different amounts of registration. A finite partial label has a precise effect even when the rest of the tame towers are already unbounded. It changes the sharp residual wild depth from a parity problem to an order-modulo-sign problem.

## Exact tame ambiguity

Over Q_p keep all prime-to-p symplectic Tate modules of a split parameter q=p^m ωu, m>0, with fixed Weil-pairing target. At finitely many primes ℓ≠p add a pointwise label on the embedded subgroup μ_(ℓ^b), or equivalently its chosen generator. Put

    T_ℓ = ord of p in (Z/ℓ^b)^×/{1,−1},
    T = lcm of the T_ℓ, with T=1 for no marks.

Two inputs give identical data iff their Teichmüller units agree and m'/m=p^(2Tz) for an integer z. Principal units remain invisible.

Indeed the unmarked theorem gives m'/m=p^(2t) and fixes ω. On the complete ℓ-adic rail the inertia-fixed line is intrinsic (m≠0); the pairing forces diagonal scalars a,a^−1. Calibrated inertia imposes a²=p^(2t), whence a=±p^t in Z_ℓ. The partial point is fixed exactly when one choice has a≡1 mod ℓ^b. These choices of sign are independent on the various coefficient rails, since different prime-primary factors pair trivially. Thus T_ℓ|t for every mark. Conversely choose those signs: a²=p^(2t) acts trivially on the Teichmüller Kummer coordinate (its order divides p−1), so the full [Tate Kummer criterion](https://people.math.harvard.edu/~ctm/home/text/others/tate/tate-unif/tate-unif.pdf) supplies compatible pairings and comparisons, fixing every marked point.

For odd ℓ the multiplicative group is cyclic, so T_ℓ=o/gcd(2,o) for o=ord_(ℓ^b)(p). For ℓ=2 and p odd, the correct formula is

    T_2 = 2^max(0,b+1−v_2(p²−1)).

For b≥2, p^t≡±1 mod 2^b iff p^(2t)≡1 mod 2^(b+1), because exactly one of p^t±1 has valuation 1; apply the valuation-of-powers identity to p². Cases b=0,1 are trivial. One must **not** substitute o/gcd(2,o) at ℓ=2: for p=3 modulo 8 the nontrivial power 3 is not −1, so T_2=2, not 1.

## The optimal hybrid depth for odd p

Suppose an external bound 0≤a=v_p(m)≤B is supplied. The tame data above give m/p^a and a mod 2T. Define

    K = max(0, B−2T+1).

No wild query is needed if K=0. Otherwise the [single principal-unit probe](https://github.com/eliottcassidy2000/abstract-structures/commit/6324750303b83fa67db7064dc1f57995cc4748dc) at depth K, with degree p^K, recovers min(a,K). If it saturates, the remaining interval [K,B] has at most 2T consecutive candidates and the tame residue selects a unique one. A full wild level p^K Galois module is another sufficient read by the finite Kummer valuation criterion.

Sharpness when K≥1 holds even if a protocol can alternate all shallower base-field p-primary modules with arbitrarily deep paired torsion diagrams on fields with v_p(e)<K. Put M=p^(K−1) and take

    q_− = p^M (1+p),      q_+ = p^(M·p^(2T)) (1+p).

Their a-values are K−1 and B. They satisfy all partial tame labels by the exact ambiguity just proved. The [low-ramification functor argument](https://github.com/eliottcassidy2000/math/commit/a019d0ba06904ac33ded523ecbb66a60706cef9f) applies with the same exponent M: the principal unit is primitive after passage to the maximal unramified subfield, so the norm confines every observable p-primary quotient coordinate to order dividing M. The ratio of parameters is h^M with h=p^(p^(2T)−1) rational. On the common geometric domain of a point of quotient coordinate r, multiply its representative by h^(Mr); this identifies the paired Galois diagrams compatibly, and includes all geometric levels below p^K. Combine it with the tame comparisons prime by prime. Hence the complete weaker data agree on two inputs, not just any fixed finite collection of queries. This extends [Euler's one-level saving](https://github.com/eliottcassidy2000/abstract-structures/commit/0740a741dd5d3afeef3a81331c42af925c2798dd) at T=1.

For p=3, the label μ_25 gives T_5=10; the label μ_32 gives T_2=8. Together T=40, so a mod 80 survives on the tame side. An external bound B≤79 needs no wild query; B=80 needs precisely one wild level. This is an observation cost conditional on a bound, not a bound on the thickness, nor a global construction.

## Related longer clocks

[Cauchy's residue clock](https://github.com/eliottcassidy2000/math/commit/d7149d4ea7652fe6fb33b04084a0bb07925ddafc) independently gives the same saturation principle from a separately known residue unit over an unramified base. When both tame marks and a separately fixed residue unit are present, the two divisibility conditions combine: if the residue unit has p-Frobenius orbit length d, the allowable change of a is a multiple of lcm(2T,d). In particular neither clock can be replaced by summing its period with the other. Also the [uniformizer shift probe](https://github.com/eliottcassidy2000/math/commit/f9447631bcb9a7dedd938b72a4e5be68d651a692) with the partial labels has the exact threshold p^(2T) in place of p². Set Q=p^(2T). If m'>m collides at m and at m+δ, then Q divides m' and m'+δ, so Q divides δ. Conversely if δ=Qe>0, m=e and m'=Q²e collide for both reads since m'+δ=Q(m+δ); for δ=0 the probe is just repeated. These perturbative and hybrid statements concern different available observations.

## Replay

Check 9,948 modular powers against the projective-order formula, and 5,550 finite admissible-valuation packets against the minimal hybrid depth.

```js
const val=(a,p)=>{let v=0;while(a%p===0){a/=p;v++;}return v};
const gcd=(a,b)=>b?gcd(b,a%b):a;
let global=0,hybrid=0;
for(const p of [2,3,5,7,11,13,17])for(const l of [2,3,5,7,11,13])if(p!==l)
for(let b=0;l**b<=500;b++){
 const N=l**b;let h=1%N,o=0;do{h=h*p%N;o++;}while(h!==1%N);
 let T=1,h0=p%N;while(h0!==1%N&&h0!==(N-1)%N){h0=h0*p%N;T++;}
 const pred=l!==2?o/gcd(o,2):2**Math.max(0,b+1-val(p*p-1,2));
 if(T!==pred)throw Error([p,l,b,T,pred]);
 h=1%N;
 for(let t=1;t<=2*o;t++){h=h*p%N;if((h===1%N||h===(N-1)%N)!==(t%T===0))throw Error([p,l,b,t,T]);global++;}
}


for(let T=1;T<=50;T++)for(let B=0;B<=110;B++){
 const K=Math.max(0,B-2*T+1),injective=k=>{
  const z=new Set(Array.from({length:B+1},(_,a)=>[a%(2*T),Math.min(a,k)].join()));
  return z.size===B+1;
 };
 if(!injective(K)|| (K&&injective(K-1)))throw Error([T,B,K]);
 hybrid++;
}
console.log({global,hybrid});```
