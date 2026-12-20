# One covering wheel persists in a divergent tower, but does not cover Frobenius zeros

This combines the [archive's period-24 Riesel wheel](https://github.com/eliottcassidy2000/math/blob/a196f94b405882f82ff5aecc3a862e33f25376f7/05-knowledge/results/two_three_wheels_synthesis_20261116/WHEELS.md), the linked [divergent automorphism tower manuscript](https://github.com/kr1staps237/Automorphism-Towers/blob/e932089df4b9e812a079f489e3b72d45b6f02b06/Divergence.pdf), and the local input to the [elliptic symmetric-power RH manuscript](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/The-Riemann-hypothesis-for-elliptic-curves-over-Q-and-their-symmetric-powers-December-19-2026/build/main.tex). The covering statement, marked tower transfer, and local nonvanishing are separate exact assertions.

## 1. Same arithmetic progression, two covering problems

Here obstinate means a positive odd integer not of the form 2^n+p with n≥1 and p prime. It does not mean avoiding p−2^n. The usual Erdős covering construction is described in [his 1950 paper, Theorem 3](https://erdosproblems.ai/wiki/library/primes/erdos_1950_integers_form_related_problems).

For k=509203 the Riesel phases (p,d,r), where d=ord_p(2) and k·2^r=1 modulo p, are
```
(3,2,0)  (5,4,1)  (7,3,2)  (13,12,7)  (17,8,7)  (241,24,3).
```
They cover every exponent modulo 24. The same six primes, with exponents negated, divide k−2^n: if n≡−r mod d, then 2^n≡k mod p. Negation is a permutation of the exponent wheel, so the two expressions are covered by the **same coefficient**, not two unrelated CRT choices.

A covering divisor could be the entire positive number k−2^n, so the reversal alone does not prove obstinacy. Exclude this exception with 127: its order of 2 is seven and k≡60 mod 127. No number p+2^j in the six-label palette and one full seven-cycle is 60 mod 127. Therefore **every integer 509203+1420470870t, t≥0, is both Riesel and obstinate**. The step is 2·127 times the six-prime product. The Riesel expressions are always larger than every covering prime, and the 127 exclusion handles equality for the obstinate expressions. This is an explicit family, not a minimality result for either problem.

## 2. Physical marked realization in the linked tower

Use the four anchor primes {3,13,17,241} in the substitution allowed in Section 9 of the linked tower paper. Its first iterate contains both the fixed AGL_1 factors for those primes and the embedded GL_4(F_2) in its variable factor. For an anchor prime the translations and its scalar 2 generate a marked clock C_p ⋊ C_d. For the remaining labels 5 and 7 use d=4 and d=3: embed the order-p multiplicative subgroup of F_(2^d)^× and the Frobenius x↦x² in GL_d(F_2), then pad to dimension four. Conjugation by Frobenius squares the translation of the multiplicative subgroup, which realizes the same action C_p ⋊ C_d. We use these six marked subgroups separately, without asserting they commute.

In each clock remember a generator c of the order-p cyclic group and the named automorphism a sending c to c². The Riesel test is the condition that a^n sends c^k to c; the obstinate test asks whether a^n sends c to c^k. Thus they interchange by reversing the clock. Each marked group is centerless because the scalar action is faithful and nontrivial. The canonical conjugation map at every tower step therefore restricts injectively to it, preserving these named tests and both covering schedules. This is a physical persistence statement, using the manuscript's structural theorem, not a claim to have replayed its Lean archive.

Every later term can keep the covers and still grow: the linked manuscript's strict order-divisibility result shows that **persistence of these periodic marked clocks does not force the full tower to stabilize or cycle**. It does not prove a nontrivial periodic orbit. Conversely abstract order divisibility alone does not specify an exponent phase.

## 3. Why the same exact-zero covering argument cannot replace the elliptic height estimate

At a good prime p for E/Q let alpha,beta denote the Hasse–Weil eigenvalues, alpha beta=p and alpha+beta=a_p. Chapter 1 of the linked manuscript passes to symmetric-power eigenvalues alpha^(m−i) beta^i (or their unitary normalization). At the jth Frobenius power their trace is a nonzero prefactor times
```
1 + z^j + ... + z^(mj),   z = beta/alpha.
```
Thus it vanishes exactly when z^j is a nonidentity (m+1)th root of unity. If z is torsion, then z+z^(−1)=a_p²/p−2 is a rational algebraic integer in {−2,−1,0,1,2}. In particular p divides a_p. The Hasse bound implies for p≥5 that a_p=0, hence z=−1. At p=2 or 3 one may also get order 4 or 6, respectively. This proves the following exact dichotomy:

* At p≥5 a local symmetric-power prime-power trace can vanish only when a_p=0 and both m and j are odd; in that case it does vanish.
* **Every j divisible by 12 is nonzero for every m≥1 and every good prime**, for every rational elliptic curve. The universal divisibility condition is sharp: y²+y=x³+x has good reduction and a_2=−2 at 2, giving order 4; y²=x³−x+2 has good reduction and a_3=3 at 3, giving order 6. For an exponent not divisible by one of those orders, choose m+1 equal to the order after taking the jth power. Then that local character vanishes.

The prior [Paley trace dictionary](https://github.com/eliottcassidy2000/math/blob/a196f94b405882f82ff5aecc3a862e33f25376f7/research/weil-paley-elliptic-three-erased-trace-rows-and-odd-unicycles.md) recovers marked local traces in its eligible models. Where a marked trace a_p is available, the determinant p fixes this entire local symmetric-power calculation. Forgetting its sign is harmless for even mj, since changing a_p to −a_p negates both eigenvalues, but is not generally harmless for odd mj. Neither local mark recovery nor the nonvanishing law gives cancellation between different primes: the manuscript instead compares a global height lower bound with a local-intersection upper bound for the same arithmetic degree. The [formalization scope](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/lean/docs/386.md) includes the elliptic m=1 case and explicitly excludes the extension to all higher symmetric powers. No new RH claim is made here.

## Short arithmetic checks

```js
const K=509203,P=[3,5,7,13,17,241],ds=[2,4,3,12,8,24],rs=[0,1,2,7,7,3];
const pow=(n,p)=>{let x=1;while(n--)x=2*x%p;return x};
for(let i=0;i<P.length;i++){
 const p=P[i],d=ds[i],r=rs[i];
 if(pow(d,p)!==1||(K%p)*pow(r,p)%p!==1||Array.from({length:d-1},(_,j)=>j+1).some(j=>pow(j,p)===1))throw Error(p);
 for(let j=0;j<7;j++)if((p+pow(j,127))%127===K%127)throw Error("equality exception");
}
for(let n=0;n<24;n++)if(!ds.some((d,i)=>n%d===rs[i]))throw Error(n);
if(2*127*P.reduce((x,y)=>x*y,1)!==1420470870)throw Error("step");
for(const [p,f,g,t] of [[2,(x,y)=>y*y+y,x=>x*x*x+x,-2],[3,(x,y)=>y*y,x=>x*x*x-x+2,3]]){
 let points=1;for(let x=0;x<p;x++)for(let y=0;y<p;y++)if((f(x,y)-g(x))%p===0)points++;
 if(p+1-points!==t)throw Error([p,points]);
}
```
