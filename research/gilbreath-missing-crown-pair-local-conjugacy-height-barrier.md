# The missing fixed-phase crown edge has a prime-local conjugacy but no integral conjugate

The actual accepted tape 3263615436 at x=308138266721941 ([exact witness](https://github.com/eliottcassidy2000/math/blob/6237e9a0f29e41fae171f2b6f066d8a4aae51633/research/gilbreath-actual-fixed-phase-missing-crown-3263615436-prime-witness.md)) and the final missing original fixed-phase tape 3623615436 have retained offset sets
```
A = {0,6,10,22,28,40,42,52,60,66,78},
B = {0,6,18,22,28,40,42,52,60,66,78}.
```
They differ by one swap, 10 ↔ 18. Their eleven-site local singular factors are identical at *every* prime p>11, not merely approximately equal. This is a marked arithmetic comparison with an exact height obstruction.

## Local conjugacy

For p>11 let σ_p be the transposition of the two root residues −10 and −18 modulo p (identity on the rest). The common nine? more precisely ten retained offsets are C=A∩B. At p=17 both swapped offsets coincide with common required residues (10 with78;18 with52), so the two excluded root phases are both forbidden for both tapes. For every other p>11 neither swapped offset shares a residue with a common retained site unless both do. This follows by factoring the nonzero differences of 10 and 18 from C: the only prime factor above 11 which occurs is17, in the respective differences68 and34. Hence σ_p bijects root phases admissible for A with those admissible for B. The local prime-tuple factors (1−ν_p/p)/(1−1/p)^11 where ν_p is the number of retained residues therefore agree exactly. At p≤11, phase271 already certifies both sets.

If we keep the *entire* sixteen-site wheel occupancy vector rather than required sites only, σ_p preserves the swapped report everywhere except the small primes 13,17,29, where the two offsets have differing additional coincidences:
```
p=13: {10,36} vs {18}
p=17: {10,78} vs {18,52} (both phases inadmissible)
p=29: {10} vs {18,76}
```
All p≥31 preserve the full report, because the only possible nonzero even difference is at most78, and a check at31,37 shows no collision involving 10 or18; above39 all sixteen residues are distinct modulo p.

On the five-prime CRT wheel for j=(x−271)/2310, the involution swaps the following j-residue pairs:
```
13: 2,4; 17: 13,0; 19: 9,10; 23: 11,1; 29: 2,26.
```
It exactly bijects the 102,960 admissible required-prime classes, but not their complete composite guards. The old tape has 264 all-five-guard classes and the new has 304. Precisely 122 are paired with all guards preserved. The other 142 old classes lose only the guard at offset76; the 182 new classes in the inverse direction lose only the guard at36. In either direction one extra prime≥41 repairs the named guard without collision. This isolates the exact small-prime gluing defect rather than pricing an entire new wheel.

## Same marked lift: impossibility and quantitative bound

The coordinatewise family (σ_p(x mod p)) together with the fixed phase271 defines a coherent profinite root address. It is **not** the residue family of any integer. In fact for the actual x above, x+10 is prime and
```
x+18 = 23·29·35591·12980147.
```
Only primes dividing x+10 or x+18 can change the chosen residue. All other primes would force a proposed integer conjugate x' to satisfy x'≡x mod p. Infinitely many unchanged primes force x'=x. But p=23 and29 actually change by +8, contradiction.

This obstruction is quantitatively visible at low precision. Fix the old base phase modulo2310 and enforce the prime-local conjugacy for all primes 13≤p≤Y. Let C_Y be the product of 2310 and the unchanged primes up to Y. Any shift Δ=x'−x must be divisible by C_Y; because an actual change is already imposed at23, Δ is nonzero thereafter. Thus |Δ|≥C_Y. The exact minimum absolute shift in the CRT progression is even stronger:
```
Y      C_Y                  nearest signed shift Δ
29     9699690              882671790
37     11125544430          -2981645907240
43     19614334830090       -2726392541382510
47     921873737014230      62687414116967640
53     48859308061754190    -12849998020241351970
59     2882699175643497210  -925346435381562604410
```
At Y=47 even the nearest shift exceeds the entire 2·10^15 region previously searched. This is a concrete obstruction to transporting the *same* integral witness through its local isomorphisms with controlled height. It does not rule out unrelated actual prime occurrences of B; it only rules out the particular local conjugacy as a global integer transport.

## Replay

The phase classes can be enumerated using the wheel builder in the [actual witness](https://github.com/eliottcassidy2000/math/blob/6237e9a0f29e41fae171f2b6f066d8a4aae51633/research/gilbreath-actual-fixed-phase-missing-crown-3263615436-prime-witness.md), then transforming each j residue by the five pairs above and counting guard unions. The height table is independent:
```js
let x=308138266721941n,M=2310n,C=2310n,delta=0n;
function inv(a,p){let x=1n;while(a*x%p!==1n)x++;return x}
for(let p0=13;p0<=59;p0++){
 if(!Array.from({length:Math.floor(Math.sqrt(p0))-1},(_,i)=>i+2).every(q=>p0%q))continue;
 let p=BigInt(p0),r=x%p,change=(r+10n)%p===0n?-8n:(r+18n)%p===0n?8n:0n;
 let k=((change-delta)%p+p)%p*inv(M%p,p)%p;delta+=k*M;M*=p;
 if(!change)C*=p;
 let small=delta<=M-delta?delta:delta-M;
 console.log(p0,C.toString(),small.toString());
}
```

This connects the concrete prime search with the earlier absolute-shtuka question: the same good-prime local information can be geometrically isomorphic at every site while the marked integral address fails the global height test. The reference to shtukas is a structural analogy, not a constructed absolute shtuka or a conjecture proof. The CRT involution and its height obstruction are unconditional.
