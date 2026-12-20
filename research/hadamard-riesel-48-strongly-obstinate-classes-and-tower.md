# The period-24 Riesel classes are already strongly obstinate

This extends the [archived period-24 wheel and phase census](https://github.com/eliottcassidy2000/math/blob/a196f94b405882f82ff5aecc3a862e33f25376f7/05-knowledge/results/harmonic_reader_residual_20261116/WHEELS.md) and keeps its [Chan–Pak divisor transfer](https://github.com/eliottcassidy2000/math/blob/a196f94b405882f82ff5aecc3a862e33f25376f7/05-knowledge/results/marked_24_13_descent_wheel_20261116/descent/RIESEL_DESCENT.md) separate from two new comparisons.

## Reflection, then close the equality loophole

Let the six primes be (3,5,7,13,17,241), of doubling orders (2,4,3,12,8,24). Write a mark r_p for the condition k ≡ 2^r_p mod p. Then p divides k−2^e exactly at e ≡ r_p, and p divides k·2^e−1 exactly at e ≡ −r_p. Thus the two divisibility tables are exact reflections. The classical k=509203 has marks (0,3,1,5,1,21); its covering system is described in [Finch-Smith and Groth, §2.2](https://cs.uwaterloo.ca/journals/JIS/VOL28/Finch/finchs1.pdf#page=5).

A cover is not enough to infer compositeness of the absolute additive difference: it could equal its selected prime. The exact extra test for **every** k in the CRT class is to look for e modulo 24, p in the bank, and s=±1 with
```
2^e + s p ≡ 2^r_q (mod q)   for all six q.
```
There are none, not just for 509203 but for **all 48 marked covers**. A congruence already rules out absolute difference 1; zero is impossible for odd k>241. Thus every k>241 in these 48 odd CRT classes modulo 11,184,810 is Riesel, and |k−2^e| is composite for every e≥0. No seventh prime or smaller-exponent exception is needed. All 48 classes are reduced, so by Dirichlet there are infinitely many prime k with both properties (relative density 48/2,211,840 = 1/46,080 among primes for this explicit subfamily). The same bank covers only 12 of the 24 phases for k+2^e; the stated result does not assert a Brier or plus-sign certificate.

## What transfers to towers, and what does not

The linked [divergent automorphism-tower construction](https://github.com/kr1staps237/Automorphism-Towers/blob/main/Divergence.pdf), Theorem 1 and end of §9, explicitly allows any four distinct odd primes in its four dihedral slots. Consequently the six Riesel primes yield 15 such divergent starting groups, one for each four-subset. The smallest of these uses 3,5,7,13 and has order 6·10·14·26·16·32 = 11,182,080. Its center growth is the same as in the paper; changing the four primes changes the fixed affine factors, not the variable central-character mechanism. The apparent “C24” in extracted PDF text is (C₂)⁴, order 16, not a cyclic factor of order 24.

Every one of the six period-24 rows is indispensable in the classical arithmetic cover, whereas four prime labels suffice in the tower. The orbit-transfer reflection is not an internal symmetry of the named cover: e↦c−e would require c ≡ 2r_p mod ord_p(2) for every p. Already the 7 and 13 marks require different c mod 3. The replay checks no such reflection for all 48 covers. Thus the tower substitution is literal, but its center-growth proof is not a covering proof.

## A symmetric-power control experiment

Take A = diag(ζ,ζ⁻¹) with ζ primitive of order 24. The symmetric-power traces of A^e are the sums of ζ^((m−2j)e), j=0,…,m. All orders are identical at e and −e. On the very same classical cover, e=1 is hit by 7 and 17 while e=−1 is hit only by 5. All unmarked symmetric powers therefore miss the difference between one and two surviving divisibility witnesses. One shifted trace suffices: the pair tr(A^e), tr(A^(e+1)) recovers sine and cosine of the phase, as sin(2π/24)≠0. This is a finite diagnosis of missing phase, **not** an objection to the [elliptic symmetric-power RH manuscript](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/The-Riemann-hypothesis-for-elliptic-curves-over-Q-and-their-symmetric-powers-December-19-2026/build/main.tex). Its advertised cancellation argument compares a global height lower bound and local Frobenius-graph intersection upper bounds on the same arithmetic degree. Neither rank-two characters alone nor a covering census supplies that comparison.

## Exact enumeration

```js
const P=[3,5,7,13,17,241], D=[2,4,3,12,8,24];
const mod=(x,p)=>((x%p)+p)%p;
const U=P.map((p,i)=>{const z=[1];for(let j=1;j<D[i];j++)z.push(2*z.at(-1)%p);return z;});
let count=0; const R=[];
function run(k,mask){
 if(k===6){
  if(mask!==0xffffff)return;
  count++;
  let plus=0;
  for(let e=0;e<24;e++){
   for(const p of P)for(const s of [-1,1]){
    if(P.every((q,j)=>mod(U[j][e%D[j]]+s*p-U[j][R[j]],q)===0))throw Error("prime equality");
   }
   if(D.every((d,j)=>mod(e-2*R[j],d)===0))throw Error("reflection");
   if(P.some((p,j)=>mod(U[j][e%D[j]]+U[j][R[j]],p)===0))plus++;
  }
  if(plus!==12)throw Error("plus");
  return;
 }
 for(let a=0;a<D[k];a++){
  let m=mask;for(let j=a;j<24;j+=D[k])m|=1<<j;
  R[k]=a;run(k+1,m);
 }
}
run(0,0); if(count!==48)throw Error(count);
```
