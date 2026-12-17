# A coherent pentagon and a moving braid fiber in one Neményi field

The older [fixed-net isothermal proof](https://github.com/eliottcassidy2000/math/blob/10973fb08c3dbaaa648d872653eb1ab495f563a1/05-knowledge/results/session285_five_web_20261112/stress/PROOF.md) has five real local parameters. The [actual Mac Lane comparison](https://github.com/eliottcassidy2000/math/blob/3aa8a5115605e214d4c524ee5b0a692b6043aa47/05-knowledge/results/nemenyi_mac_lane_conductor_pentagon_20261209/README.md) keeps the named entering and leaving states when four marked graph spans are bracketed. The [global pressure calculation](https://github.com/eliottcassidy2000/math/blob/5cda79bbbf7836cb191dd33116748423d9f6980c/research/nemenyi-mac-lane-global-pressure-monodromy.md) shows that all bracketings can agree even if the return is a shear. This note realizes a stronger braid/tensor comparison on **one concrete isothermal net**: the ordered marked factors have infinite real Hurwitz period and a sharp prime-power return delay, while the entire endpoint matrix and its contracted tensor are unchanged by the braid.

Historical sources: [Neményi’s isothermal stress work](https://doi.org/10.1002/zamm.19330130506), [Mac Lane's natural associativity](https://www.mscs.dal.ca/~selinger/papers/papers/graphical-bib/public/MacLane-natural-associativity-and-commutativity-1963.pdf). The arithmetic comparison here is a small integral model, not an identification with the full [arithmetic tensor geometry manuscript](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Arithmetic-tensor-geometry-December-11-2026/paper.pdf), nor a recovery of an absolute shtuka.

## Two branch loops, two integral pressure reflections

Use the twice-punctured complex plane with z≠0,1. On the continued chart put h=(z(z−1))^(−1/2), a nowhere zero squared derivative on each chart. Its branch changes multiply h by −1. The unordered real/imaginary isothermal net from the local square root is unaffected: its two coordinate foliations may be interchanged. As in the archived pressure formula, write the deviator and pressure transport using
     
    q = h(a|z|² + b z + conjugate(b) conjugate(z) + c),
    dp = −2 Re[h(a z + conjugate(b)) dz].

Restrict to a=0, b=iβ, c=0 for the two-coordinate calculation, with β real, and use the dimensionless pressure coordinate u=p/(−4π). The degeneracy on an isotropic line uses the archive's continuation convention; on a bounded neighborhood of the loops one can instead retain a sufficiently large constant c for nondegenerate local axes. It transforms by the same branch sign and does not enter the pressure increment.

Use t with z=(1+cosh t)/2, choosing real t₀>0 at the basepoint z₀>1. Here h dz=dt. A marked meridian around 1 reflects t about 0; a meridian around 0 reflects t about πi. This follows from the simple quadratic ramification at those two t-values and can be realized by approaching them on the continued t-chart. Thus their endpoint maps are t↦−t and t↦2πi−t. Both flip β. The imaginary changes in t are respectively 0 and 2π, so in (β,u) the two physical continuation matrices are exactly

    A = [−1  0; 1  1]    around 0,
    B = [−1  0; 0  1]    around 1.

The normalization removes the common period unit, not the pressure change. With matrix products read right-to-left, H=AB=I−E₂₁ is a primitive translation shear. The field is local and continued along the loops; single-valued global stress for arbitrary β is neither assumed nor concluded.

## One marked coefficient remembers the whole crossing history

Use the earlier [finite braid convention](https://github.com/eliottcassidy2000/abstract-structures/blob/f87fa7147d57e55438bf08c863e5f1fedcbbbef8/research/braid-endpoint-fiber-exact-prime-power-return.md), β_H(X,Y)=(Y,Y⁻¹XY). The product stays fixed; a double crossing conjugates both factors by H⁻¹. Since E₂₁²=0,

    A_n = H⁻ⁿ A Hⁿ = [−1 0; 1−2n 1],
    B_n = H⁻ⁿ B Hⁿ = [−1 0;  −2n 1],
    A_n B_n = H

after n double crossings. These are integral throughout. There is no positive marked period over the reals. In the normalized integer model modulo pᴺ the exact period is

    p^max(0,N−v_p(2)).

Thus at odd primes the period is pᴺ, but at 2 the first digit misses *every* double crossing and each subsequent digit restores one binary place. This differs from the archive's diagonal-unit example: here the whole endpoint is a nontrivial unipotent, and the dyadic loss comes from the two genuine branch reflections. More generally the same calculation on A=[−1 0;a 1], B=[−1 0;b 1] gives drift −2n(a−b), so the denominator test depends on the marked pressure difference as well as the involution. The endpoint read itself is constant as n varies; its own repeated-loop order is a different question.

Put B_n, A_n and an identity seam around a directed triangle with named ports, so their contracted operator is H. This is a triangle of **weighted comparisons on tournament addresses**, not a property of an unweighted tournament and not a diagram of Mac Lane's pentagon. If one first retains the A_n input leg of the copy tensor D=e₁⊗e₁⊗e₁+e₂⊗e₂⊗e₂, its difference from the initial tensor is

    ((A_n−A)⊗I⊗I)D = −2n e₂⊗e₁⊗e₁.

Thus a single named integral coefficient sees the exact crossing period that contraction erases. In contrast, when any four successive marked arc spans are rebracketed, every parenthesization keeps the same five states, so the two pentagon routes agree exactly. That is **coherence of composition**, not identity of the meridian return, and not invariance of a chosen factor under a braid.

## What the older sessions contribute

- [September 30: Collatz carry and operator coherence](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/collatz_pentagon_operator_coherence_20260930.md) separates rebracketing from exchanging two operators; the isothermal example has the same distinction with a pressure shear instead of a carry.
- [November 12: fixed-net local five-parameter stress](https://github.com/eliottcassidy2000/math/blob/10973fb08c3dbaaa648d872653eb1ab495f563a1/05-knowledge/results/session285_five_web_20261112/stress/PROOF.md) supplies the physical pressure action, not “five” as a universal period.
- [December 8: Pythagorean Baxter relays](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/pythagorean_baxter_tournament_relays_20261208/README.md) compare actual marked three-strand words. Here the crossing changes the factors while preserving their product, so it is a related but distinct operation.
- [December 9: the single-field pressure/deviator pentagon](https://github.com/eliottcassidy2000/math/blob/3aa8a5115605e214d4c524ee5b0a692b6043aa47/05-knowledge/results/nemenyi_mac_lane_conductor_pentagon_20261209/README.md) already separated the one-field shear, angular return, and list of shared states. The two genuine branch reflections above combine these distinctions with a braid fiber.
- [December 12: the tournament seam tensor APB](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/ramanujan_tournament_frobenius_registered_seam_tensor_20261212.md) requires the actual named middle registration. Here retaining the single mixed coefficient suffices for one marked family, not arbitrary middle registrations.
- [December 15: isothermal second-digit Smith delay](https://github.com/eliottcassidy2000/math/blob/5cda79bbbf7836cb191dd33116748423d9f6980c/research/nemenyi-mac-lane-prime-power-endpoint-smith_20261215.md) charges for endpoint compression at a golden conductor. Here the missing factor 2 comes from the pressure reflections; the mechanisms are not the same Smith problem.
- [Registered braid and tensor archive](https://github.com/eliottcassidy2000/math/blob/9e80479a63eb1125f6281ed376091a21845a35f1/research/braid-transport-arithmetic-tensor-geometry-archive-concordance.md) keeps endpoint, orbit and intermediate lattice distinct. The concrete net realizes the endpoint/factor distinction without relying on a drawing or a numerical coincidence.

A useful next question is whether retaining the actual complex **displacement** periods on this same logarithmic cover gives an independent coefficient or just a reexpression of the pressure shear. The [older stress/displacement classification](https://github.com/eliottcassidy2000/math/blob/5cda79bbbf7836cb191dd33116748423d9f6980c/research/nemenyi-global-dimension-pairs-and-pentagon-monodromy.md) shows there is no general reason to identify the two.

## Exact modular replay

```js
const eq=(A,B)=>String(A)===String(B);
const mul=([a,b,c,d],[e,f,g,h],m)=>[a*e+b*g,a*f+b*h,c*e+d*g,c*f+d*h].map(z=>(z%m+m)%m);
const inv=([a,b,c,d],m)=>{
 const t=(a*d-b*c)%m;if(t!==1&&t!==-1&&t!==m-1&&t!==1-m)throw Error("det");
 return [d,-b,-c,a].map(z=>(z*(t===1||t===1-m?1:-1)%m+m)%m);
};
const pos=(x,m)=>(x%m+m)%m;
let checked=0;
for(const p of [2,3,5,7,11])for(let N=1;N<=4;N++){
 const m=p**N,a=[m-1,0,1,1],b=[m-1,0,0,1],H=mul(a,b,m);
 let A=a,B=b;
 const period=m/(p===2?2:1);
 for(let n=1;n<=period;n++){
  for(let k=0;k<2;k++)[A,B]=[B,mul(mul(inv(B,m),A,m),B,m)];
  if(!eq(mul(A,B,m),H)||!eq(A,[m-1,0,pos(1-2*n,m),1])||!eq(B,[m-1,0,pos(-2*n,m),1])||(eq(A,a)!==(n===period)))throw Error([p,N,n]);
  checked++;
 }
}
if(checked!==19819)throw Error(checked);
```
