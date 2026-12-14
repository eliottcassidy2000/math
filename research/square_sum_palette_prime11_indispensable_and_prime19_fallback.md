# Prime 11 is indispensable for the top 7-stack palette; a sharp prime-19 fallback

Let the port conflict test at modulus m be whether r²+s²−2C is a square mod m, with zero included. A palette is independent even at repeated residues. Assume C≡23 mod 24, C mod 5 is 2 or 3, and C is a nonzero square mod 7.

**Result.** Any certified finite palette omitting prime 11 has density at most **1327/1710**, strictly below 4183/5390. This bound holds even if 11 is used when C is a nonsquare mod 11. If C≡0 mod 19 then the fallback bound is attained (without 11). Thus in this regime the 4183/5390 plateau occurs exactly on the previously listed 36 classes mod 9240, and every realizing modulus needs 11. The fallback is exact on 30 nonsquare-11 classes mod 175560. These statements concern congruence certificates, not the integer independence number.

[Base 7-stack, tensor lemma and uniform spectral bound](https://github.com/eliottcassidy2000/math/blob/032027b89df05fbaa7bea078a99ff4d42a8bb9dc/research/square_sum_center23_exact_all_moduli_palette_20261214.md).

## The missing zero row

Use the base paper's a(G)=max |I|/(|I|+|N(I)|) and compute all sizes per p^(k−1) lifts of one root residue. Project I to its set S of root-square types mod p. For strict edges (nonzero square) an active type transmits to the entire neighbor fiber, so the resulting neighbor mass b is a lower bound. A type x≠0 has weight 2. If x,y≠0 and x+y=2C mod p, then at precision p^k their two fibers have a perfect conflict matching: match square values u to 2C−u and biject their two lifts by the two Hensel signs. For x=y this can be taken as an involution; fixed points are loops. So distinct matched fibers used by I have combined mass at most 2, and a self-matched fiber contributes at most 1. If only one matched fiber is active, its selected mass also contributes to N(I) on the opposite side, provided that side is outside the strict neighborhood.

For p≥101 the spectral bound from the base proof gives 13|I|≤6|N(I)| already at the strict level, using the increasing inequality 13(2√p+2)≤3(p−3). Multiplication by a unit square lets the finite replay normalize to C=0,1,or the least nonsquare. Test p=11 only in the nonsquare case. Here are **all** projected supports that fail the strict 13-to-6 test; the zero edges repair them at every precision:

| p,C | S | strict b | repair |
|---|---|---:|---|
|11,2|{3}|4|If selected mass is u≤2, add u neighbors in type 1; then 13u≤6(4+u).|
|11,2|{0,3}|6|Likewise add u in type 1, outside the strict neighborhood; selected mass ≤1+u.|
|13,2|{1,3}|7|These are opposite fibers; combined selected mass ≤2.|
|17,1|{1,4,8} or {1,4,15}|11|Type 1 matches itself; total selected mass ≤5.|

Thus a(H)≤6/19 for any product H of prime-power factors at p≥11, provided 11 is omitted or C is a nonsquare there; use the base proof's tensor theorem. Factors may always be adjoined to an existing modulus by pulling the palette back, without changing its density.

## Transfer and attainment

In the 7-stack bound from the base proof, retain the weaker expansion ρ=7/4 on the remainder H (the stronger result just proved also implies this). The coefficient on the mass s remains negative. In the central E fiber, use a(E)≤2/7<6/19, so the contribution is at most (6/19)/7 in place of (4/11)/7. The 7-stack density cap becomes (2/7)(1+3/7+6/(7·19))=8/19. The 5-local relay sends this to 2/5+(8/19)/5=46/95, and the dyadic/ternary relay sends it to 13/18+(46/95)/9=1327/1710.

When 19 divides C, the square types 5,16,17 mod 19 have all pairwise sums, including doubles, nonsquare. Taking their six roots gives a density-6/19 certificate. Put that certificate in the E fiber and use the same outer choices as the 4/11 construction. Every bound is attained; the CRT count of exact fallback classes with nonsquare C mod 11 is 2·3·5=30. We do not claim the bound is attained for the remaining nonsquare-11 centers.

## Exact finite replay (JavaScript)

```js
const P=[11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97];
const expected=new Set(["11:2:3","11:2:0,3","13:2:1,3","17:1:1,4,8","17:1:1,4,15"]);
function squares(p){return [...new Set(Array.from({length:p},(_,i)=>i*i%p))].sort((a,b)=>a-b)}
for(const p of P){
 const Q=squares(p),w=x=>x?2:1;
 const non=Array.from({length:p},(_,i)=>i).find(x=>!Q.includes(x));
 for(const C of p===11?[non]:[0,1,non]){
  const unit=(x,y)=>{const s=(x+y-2*C+2*p)%p;return s!==0&&Q.includes(s)};
  const X=Q.filter(x=>!unit(x,x));
  function rec(i,S){
   if(i===X.length){
    const N=Q.filter(y=>S.some(x=>unit(x,y)));
    const n=S.reduce((s,x)=>s+w(x),0),b=N.reduce((s,x)=>s+w(x),0);
    if(13*n>6*b&&!expected.delete([p,C,S.join(",")].join(":")))throw Error([p,C,S,n,b]);
    return;
   }
   rec(i+1,S);
   if(S.every(s=>!unit(s,X[i])))rec(i+1,[...S,X[i]]);
  }
  rec(0,[]);
 }
}
if(expected.size)throw Error([...expected]);
const S=[5,16,17];
for(const x of S)for(const y of S)if(squares(19).includes((x+y)%19))throw Error([x,y]);
```

## Archive draws

- [Simplicial carry fibers](https://github.com/eliottcassidy2000/math/blob/bc93ed6d8204a2a305c9dc163c0c6fd040748a60/05-knowledge/results/simplicial_carry_fiber_prescription_20261210.md): a whole residue fiber may have an independent description, but admissibility is decided by a cross-fiber addition rule.
- [Age-structured cap audit](https://github.com/eliottcassidy2000/math/blob/e4b3ddeb6b56425b54a98a6764e2afe886f6107c/05-knowledge/results/age_structured_caps_audit_20261115/README.md): separate replay of a finite list from the uniform cap, here proved by the exact zero matching.
- [Ramified Eisenstein direction image](https://github.com/eliottcassidy2000/math/blob/612479b376d25f84c06589f08324282ff6a2907f/05-knowledge/results/lagrange_hadwiger_exact_ramified_residue_steps_20261211.md): a visible quotient test can miss an exact relation at higher precision; here the missing relation is the literal involution u↦2C−u, not just a probable lift.

## Periodic integer banks

The [local-to-global refinement theorem](https://github.com/eliottcassidy2000/math/blob/5cfe74ed7a315128e4f0c983a023a38f3218dee3/research/square_sum_center23_periodic_port_banks_local_global_20261214.md) applies to every center in the regime above: C≡23 mod 24 implies C≡3 mod 4, so a prime p≡3 mod 4 divides 2C to an odd exponent. Every independent periodic set of integer roots therefore pulls back to a finite certified palette of the same density. Consequently the nonsquare-11 bound and the attained prime-19 fallback hold among **all periodic integer banks** at these centers, not only explicitly certified ones. Moreover, if an integer bank has period coprime to 11, the local refinement uses no new odd prime (it only raises precisions at primes dividing 2M); it cannot reach the top plateau. Nonperiodic banks remain outside this argument.

## Ramified-seven fallback and nonperiodic comparison

Replace the nonzero-square condition at 7 by 7|C. By the [center-287 analysis](https://github.com/eliottcassidy2000/math/blob/e940be2f429bc81ccf8e8b8b57e8ded98486951e/research/square_sum_center287_exact_all_moduli_palette_20261214.md), a of the 7-power chart is at most 1/7. Hence the tensor bound now gives B≤6/19 directly when 11 is omitted or the center is nonsquare at 11. The 5 and dyadic/ternary transfers give 13/18+(2/5+6/(5·19))/9=147/190. This is exact if 19|C, using the same six-root certificate, also among all periodic integer banks by local-to-global refinement. In particular it is exact on 2·5=10 nonsquare-11 center classes mod 175560.

The [large-prime isolation argument](https://github.com/eliottcassidy2000/math/blob/b5588740e318d61f5b618c6a2c9fdd221868c20f/research/square_sum_fixed_center_large_prime_isolated_ports_20261214.md) can then recover half the omitted mass at each large height, yielding integer banks of density at least 3037/3420−o(1) in the square-unit 7 fallback and 337/380−o(1) in the ramified 7 fallback. These finite-window improvements do not make either periodic bound an unrestricted optimum.
