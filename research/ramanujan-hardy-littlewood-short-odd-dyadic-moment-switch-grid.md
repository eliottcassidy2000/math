# A shorter exact-torsion switch grid, sharp at three moments

The [joint moment-wheel argument](https://github.com/eliottcassidy2000/math/blob/979f799b900a215507f0609179c95569f7bc31b1/research/riemann-hardy-littlewood-moment-averaged-power-wheel-exact-torsion.md) places binary Prouhet switches in disjoint intervals, with a common stride. Its dyadic/ternary pair is not required. Replace the ternary stencil by an odd superincreasing stencil. The paired stride is then O(2^r), not O(3^r), while the **exact same forced coset** survives for every base. At r=3, an 18-site bank is genuinely shortest in the two-disjoint-interval model.

## Odd steps suffice

For a step sequence E, set P_E(X)=∏(1−X^e), e∈E. Distinct subset sums guarantee coefficients in {−1,0,1}; each interval reserves width 1+sum(E). The plus and minus sites have identical power sums in degrees 0 through r−1 because P_E is a multiple of (1−X)^r. Swap the 0 and 1 digits at all the signed sites to preserve exactly the histogram and every positional moment in that range. No constraint is placed on unused sites.

Use the usual dyadic steps (1,2,4,…) and greedy odd steps (1,3,5,11,21,43,…): each odd step is the least positive odd integer exceeding all previous steps' sum. If D_r is their sum, D_0=0 and D_r=2D_(r−1)+1 for odd r, +2 for even r. Hence D_r=(8·2^r−9+(−1)^r)/6. The combined width is 2^r+D_r+1; at r=3 the widths are 8 and 10, rather than 8 and 14.

Write S_e(b)=1+b+…+b^(e−1). After removing the common (1−b)^r, the two responses are products of S_e(b). If a prime p divides both, it divides S_d(b) for a power of two d and S_e(b) for an odd e. If b≡0 mod p neither can vanish; if b≡1 mod p both d and e would be divisible by p; otherwise the order of b divides gcd(d,e)=1. All three cases give contradictions. Thus the normalized responses are coprime **as integers**, including at primes where one stencil is entirely silent. Shifts only introduce units on moduli coprime to b.

In particular the joint-phase proof goes through on this shorter common grid verbatim. The switchable footprint still has exactly 2^r signed sites in each reserved interval. This shortens the deterministic periodic bank, not the claimed range of r for any stated asymptotic error estimate. It is an integer-digit result, not a prime-weighted Hardy–Littlewood estimate.

## Exact minimum for three moments

Restrict to two signed stencils in disjoint enclosing intervals with individual widths w, coefficients in {−1,0,1}, endpoints nonzero, and raw moments 0,1,2 vanishing. Normalizing by reflection of sign (choose leading coefficient +1), the exhaustive binary evaluations for widths up to ten are:

| w | possible P(2) |
|---:|:---|
| 1–6 | none |
| 7 | 21 |
| 8 | 45 |
| 9 | 93, 105 |
| 10 | 189, 217, 315 |

Below total width 18, both evaluations are divisible by 3 unless one is 217 at width 10. The only partner then has width 7 and value 21, and their gcd is 7. Since the forced torsion is 1 at base 2, either common divisor is an unwanted odd wheel prime. Width 18 attains exact torsion in *every* base by the preceding proof. This lower bound does not apply to overlapping supports or to larger banks of switch types.

Replay:
```js
const wanted = [[],[],[],[],[],[],[],[21],[45],[93,105],[189,217,315]];
for(let w=1;w<=10;w++){
 const hits=[];
 function go(i,s,t,u,v){
  if(i===w){if(!s&&!t&&!u)hits.push(v);return;}
  const C=i===w-1?[1]:i===0?[-1,1]:[-1,0,1];
  for(const c of C)go(i+1,s+c,t+i*c,u+i*i*c,v+c*2**i);
 }
 go(0,0,0,0,0);
 if(String(hits.sort((x,y)=>x-y))!==String(wanted[w]))throw Error(w);
}
```

The structural split is between cancellation in the moment matrix (the root at 1 and its multiplicity) and agreement on cyclic wheels (orders dividing the step lengths). The former is identical for both switches; the latter is disjoint beyond the forced torsion. The distinction is useful whenever two reads must retain the same integer invariant without sharing a modular blind spot.
