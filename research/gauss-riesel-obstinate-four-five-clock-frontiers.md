# Four and five prime clocks: sharp coverage, and the reflected obstinate rail

The [archived period-24 cover](../05-knowledge/results/logarithmic_repairs_covers_20261116/CLOCKS.md) uses 3, 5, 7, 13, 17, 241. Here is a bound **without any cap on the period or chosen primes**: one exponent class for each of four distinct odd primes covers at most **15/16** of the exponents; five cover at most **31/32**. Both sharp cases are the nested dyadic classes, with primes {3,5,17,257} and {3,5,17,257,65537}, respectively. Consequently at least six primes are needed for a finite cover of either dyadic rail, and six are sufficient by the period-24 construction. This is a theorem about finite certificates, not the least Riesel coefficient or a claim that every Riesel number has a finite cover.

## Proof of the sharp density bounds

A prime contributes either no phase or a single exponent class of period d=ord_p(2). On a residue class modulo 2^a it contributes at most a fraction gcd(d,2^a)/d of that class, or zero if incompatible. Its effective period there is d/gcd(d,2^a). The primes of orders 2,3,4,5,7,8,10,12,16,32 are respectively 3,7,5,31,127,17,11,13,257,65537, each unique. There is no prime of order 6 since 2^6−1=63. These small statements follow by factoring the corresponding cyclotomic values at 2; the orders 16 and 32 follow from the Fermat factors 257 and 65537.

*Without order 2.* For four clocks, omitting one of orders 3,4,5,7 bounds the sum of four densities by at most 1/3+1/4+1/5+1/8 <15/16. If all occur, their periods are pairwise coprime and the covered fraction is 1−(2/3)(3/4)(4/5)(6/7)=23/35. For five clocks, missing any of 3,4,5 gives at most 1/3+1/4+1/7+1/8+1/9 <31/32 (bound each other omission by replacing the missing smaller period in that expression). If all three occur they cover exactly 3/5, and the remaining two add at most 2/7.

*With order 2 but no useful order 4.* Work on the other parity. The smallest effective periods after excluding a usable order 4 are 3,4,5,5, with distinct clocks: order 6 is absent, and effective periods 3 and 4 each occur only once. Thus three remaining clocks cover at most 1/3+1/4+1/5 of that parity. Four cover at most 9/10: if effective 3 and 4 both occur, their pair covers exactly 1/2, and the other two add at most 2/5. If either is missing use 1/3+1/5+1/5+1/6 ≤9/10, or 1/4+3/5 ≤9/10. An order-4 clock on the already-covered parity is irrelevant.

*With useful orders 2 and 4.* One residue modulo 4 remains. For four clocks, the two effective periods can cover at most 3/4 of it. Effective period 2 occurs only at order 8; with effective period 3 its union is 2/3 by coprimality, with period 4 it can reach 3/4 by nesting, and with periods ≥5 it falls short. If period 2 is absent the two cover at most 2/3. Thus the maximum is 3/4+(1/4)(3/4)=15/16, with the fourth clock of original order 16.

For five clocks, if order 8 is absent or incompatible, the remaining effective periods on the last residue modulo 4 are at least 3,3,4; so the crude density sum is insufficient. Use the actual overlap: when both threes occur, they cover at most 2/3, and a period 4 is coprime to them and can add at most 1/12. A period 5 is also coprime; a period ≥6 adds at most 1/6. If at most one three occurs, the next two periods are at least 4 and 5 (effective four occurs only once). Thus in every case the covered fraction there is <7/8. If order 8 is useful there remains one residue modulo 8. The last two effective periods have maximum union 3/4 by the same two-clock argument: effective 2 is unique (order 16) and period 4 is unique (order 32). The maximum is consequently 7/8+(1/8)(3/4)=31/32. All equality cases require the nested complements just described.

## Reflection from Riesel to obstinate and a second precision layer

For any odd prime p, the phase of a p-divisor of k·2^n−1 reflects to its negative phase for k−2^n. More strongly periodic extension of the first phase to negative n yields the exact p-adic valuation identity, since multiplication by 2^n is a p-adic unit:
```
v_p(k−2^n) = v_p(k·2^(−n)−1).
```
This transfers named factors, multiplicity and all higher valuations, not only coverage frequency. On the period-24 wheel the [48 archived coefficient classes](../05-knowledge/results/logarithmic_repairs_covers_20261116/CLOCKS.md) all yield odd obstinate lifts: none is congruent modulo 5,592,405 to p+2^j for any of the six labels p and j mod 24. Thus p can never equal the positive difference it guards. It is important to check this exception; bare divisibility alone is not an obstinacy certificate.

At the next layer all six orders lift from d to pd. Conditional on an exponent slot r mod 24, the square-divisibility tests at primes other than 3 have independent probabilities 1/p on those factors already present; each imposes a condition on the quotient (n−r)/24 modulo a different prime. The square phase for 3 instead lies entirely in the original slots: k mod 9 selects one of three lifts of its period-2 phase to period 6. Evaluating the 24-slot sum gives exactly **two densities** for at least one of the six prime squares to divide:
- 53579/213044 when the 9-phase agrees with the 7-phase modulo 3;
- 1231681/4473924 for either of the other two lifts.

The two normalized covering patterns give the same values, and no lift at 5,7,13,17,241 changes them. Reflection proves those densities on the subtractive obstinate rail as well (over the exponents for which the modular expression is considered; this is not a density of positive representations of a fixed k).

```js
const P=[3,5,7,13,17,241], D=[2,4,3,12,8,24], M=5592405;
for(const g of [3968308,3177553]){
 for(let h=0,k=g;h<24;h++,k=2*k%M){
  for(const p of P)for(let j=0,b=1;j<24;j++,b=2*b%M)
   if((b+p)%M===k)throw Error("prime-equality exception");
 }
}
const expected=[11251590n,12316810n,12316810n], Q=BigInt(M/3);
for(const r of [[0,1,0,7,3,23],[0,1,0,11,3,7]])for(let i=0;i<3;i++){
 let noSquare=0n;
 for(let e=0;e<24;e++)if(e%6!==r[0]+2*i){
  let n=Q;for(let j=1;j<P.length;j++)if(e%D[j]===r[j]){
   const p=BigInt(P[j]);n=n/p*(p-1n);
  }
  noSquare+=n;
 }
 if(24n*Q-noSquare!==expected[i])throw Error("density");
}
```

## What transfers to the new sources

The linked [Divergence paper](https://github.com/kr1staps237/Automorphism-Towers/blob/main/Divergence.pdf), Theorem 1 and Lemma 2, finds a divergent tower from a finite centerful group. Its four distinct odd dihedral labels can be chosen freely; they supply four copies of the center in the next variable factor, whereas the center/action calculation keeps the process going. The paper explicitly permits any four distinct odd prime labels. This means the same sharp Fermat quartet {3,5,17,257} is a valid divergent-tower seed yet leaves 1/16 of the dyadic phases uncovered. It **cannot** be a complete arithmetic cover, and no other quartet can. This cleanly separates what four labels do in the two constructions. The paper does not solve the separate periodic-nonconstant automorphism-cycle question, and this comparison does not turn a missing congruence class into a prime or a Collatz counterexample.

In the [elliptic symmetric-powers preprint](https://github.com/openai/math/blob/main/preprints/The-Riemann-hypothesis-for-elliptic-curves-over-Q-and-their-symmetric-powers-December-19-2026/README.md), the named invariants are local Frobenius traces; its stated proof route compares global arithmetic heights with local intersection estimates. For the finite cover there is a literal but weaker analogue: if m(e) counts the labels at slot e, the diagonal form with entries m(e)−1 is positive semidefinite exactly when the cover is complete. Testing all characters with their absolute phases retains this operator; testing only its average does not. There is no local-to-global height estimate in this finite identity. Compare the [archived Leech/clock phase split](../05-knowledge/results/harmonic_reader_residual_20261116/WHEELS.md), [tagged tower overlap](./automorphism-tower-tagged-carry-exact-transporter.md), and [two/three wheel factorization](../05-knowledge/results/two_three_wheels_synthesis_20261116/WHEELS.md).

## Every higher layer: the exact 21-adic decay of the density split

The split at squares persists at every power s≥2; its magnitude is exactly **1/(2·21^(s−1))**. This is stronger than just two numerical densities. In either normalized 24-wheel the only labels on the even slots are 3 and 7. The 3-power event is one class modulo 2·3^(s−1), lying entirely in the aligned or nonaligned residue modulo 6 fixed by the first lift. Its unconditional density is 1/(2·3^(s−1)). If its class is aligned with 7 modulo 3, the 7-power event intersects it in exactly a fraction 1/7^(s−1), by CRT, since the 7-power period is 3·7^(s−1). In the other two 9-phases the two events are disjoint. All other prime-power events are on the odd slots, so cannot change the subtraction. The density difference is precisely the intersection density and does not require computing the odd slots. This also works with unequal exponents s3≥2 and s7≥1, with difference 1/(2·3^(s3−1)·7^(s7−1)).

The order lifting used here is elementary: for each p in the wheel, direct evaluation shows 2^ord_p(2)−1 is divisible by p but not p²; the binomial valuation then raises order by p at each step. Reflecting exponents transfers the whole split to the obstinate rail. This identifies the archive's 21-clock as a product of two named valuation costs, not a new assertion about primes on uncovered exponents.
