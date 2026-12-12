# The signed Pythagorean rail has a unique all-prime even-leg ratio

The archive's [odd-square bracket theorem](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/procgen_numerology_20260923_odd_square_brackets.md) singles out 2,3,11: for those primes, p and 2p are in the same bracket ((2n−1)²,(2n+1)²]. The next bracket after (9,25] already has endpoint ratio 49/25<2, and the ratio decreases. This is an exact finite-prime filter, not a theorem about the length of a Collatz excursion.

There is an independent uniqueness on the [signed Berggren rails in the Chan–Pak archive](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/chanpak_berggren_divisor_twins_20261123/README.md). Let p≥3 be odd, σ=±1, and q=2p+σ. The odd-factor splits (1,pq) and (p,q) are coprime and each realizes a primitive right triangle with odd leg pq, because an odd coprime pair u<v gives the other leg (v²−u²)/2. The ratio of the larger to smaller even legs is

    R = ((pq)²−1)/(q²−p²)
      = (2p−σ)(2p²+σp+1)/(3p+σ).

Modulo d=3p+σ, multiplying the numerator by 27 gives −40σ, and d is coprime to 27. Thus R is integral iff d divides 40. The four possibilities (p,σ,R) are (3,+,11), (13,+,220), (3,−,14), (7,−,69). The only one making p,q,R simultaneously prime is

    (p,q,R)=(3,7,11),   q=2·3+1,   pq=21=2·11−1.

The triangles are (20,21,29) and (21,220,221). The prime 2 is the branch multiplier, not an extra odd input. In the [separate level-11 arithmetic note](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/level11_prime_area_2_3_11_20261204/README.md) the local factors produce Euclid parameter pairs (3,4) and (11,10), giving odd legs 7 and 21 by a different rule. Neither arithmetic rule guarantees tournament Hamilton heights equal those integers.

One more literal translation preserves a named action rather than a number. In the archived [eleven-square rational Collatz cycle chart](https://github.com/eliottcassidy2000/math/blob/main/01-canon/theorems/THM-4592-the-eleven-squares-fibonacci-torus-is-the-period-five-collatz-cycle-set.md), the two nonzero period-five orbits reduce to the two multiplication-by-4 orbits modulo 11. On the [ternary Golay syndrome chart](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/gold_budget_golden_golay_20261019.md), let ζ be a primitive eleventh root in F₂₄₃ and take the named syndrome ∑v_i ζ^i for v_i∈F₃. Permuting the coordinates i↦4i sends that syndrome to its fourth Frobenius iterate, because 4≡3⁴ mod 11. This is the same marked index action of order five. It is not an identification of Gallai cutoff, ternary error correction, and integer Collatz descent.

## Integer replay

```js
const rows=[];
for(let p=3;p<10000;p+=2)for(const s of [-1,1]){
 const q=2*p+s,N=(2*p-s)*(2*p*p+s*p+1),d=3*p+s;
 if((27*N+40*s)%d)throw Error("identity");
 if((N%d===0)!==(40%d===0))throw Error("criterion");
 if(N%d===0)rows.push([p,q,s,N/d]);
}
if(JSON.stringify(rows)!=="[[3,5,-1,14],[3,7,1,11],[7,13,-1,69],[13,27,1,220]]")
 throw Error(JSON.stringify(rows));
console.log(rows);
```
