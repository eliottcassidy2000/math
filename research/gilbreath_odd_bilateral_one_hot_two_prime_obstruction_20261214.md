# Two missing primes eliminate every cheapest odd binary-height rib pair

[Ramanujan's one-hot classification](https://github.com/eliottcassidy2000/math/blob/1b4b99c2a2916fa8219a59eac2327c84a0c480f3/research/ramanujan_gilbreath_bilateral_single_columns_and_integer_pareto.md) gives numerical staying bills (2,2) for nonconstant positive words at many odd lengths with odd total parity. We show that the two-height optimizers **never** occur on actual consecutive prime runs above 7 if 5 and 7 are missing from the run modulus. The sieve statement concerns *all* odd widths, not just a bounded census.

Normalize the half-gaps to m{1,2}, gcd(m,35)=1, and take an odd number n≥3 of gaps with odd total divided parity. If the nonconstant word pays at most 2m at each rib, subtract 1 from every divided gap. The resulting bit word has even weight, and both Pascal edge words must be one-hot. By the classification it has the form

    b_i = [i contains h bitwise],    h=n mod 2^r for a set bit r of n.

The number h is odd: r=0 would give h=0 and the constant all-2 tape, which is excluded. Thus the first h gaps are all 1, and h≥5 is already impossible modulo 5: four consecutive unit gaps give five named positions, which exhaust the wheel after dividing by 2m. Only h=1 and h=3 remain.

* h=1 gives alternating 1,2 from the left, with floor(n/2) gaps equal to 2. Even weight forces n≡1 mod 4, hence n≥5. The first five gaps give prefix positions 0,1,3,4,6,7, which exhaust mod 5.
* h=3 gives repeated 1,1,1,2, with floor(n/4) gaps equal to 2. Odd n and h=3 force n≡3 mod 4; even weight strengthens this to n≡3 mod 8. The first possible nonconstant packet has n≥11. Its first eleven gaps give prefix positions 0,1,2,3,5,6,7,8,10,11,12,13, which exhaust mod 7.

Therefore at least one staying bill is ≥3m. This applies in particular at m=3. The exclusions are exact for the two-height condition: a single [unit-difference ramp](https://github.com/eliottcassidy2000/math/blob/cadbe7c89a2dcadb12f4a39ca6be99e4f1a83253/research/gilbreath_bilateral_toll_last_mark_20261214.md) with larger gaps can keep both bills low against a fixed wheel. Also this does not exclude the constant all-1 (1,1) packet at small width, and charges the two ribs rather than a particular wall route.

The primes are both needed for this uniform wheel result: modulo 5 the h=3 periodic case survives at every n=11,19,27,…, since its period mass is 5 and it visits four classes; modulo 7 the five-gap witness (1,2,1,2,1) survives. If one of the screening primes divides m, its test no longer has this force.

## General finite cutoff via periodic mass

For fixed m, let ℓ be the least missing odd screening prime. Then h≤ℓ−2 by the initial unit stretch. For each permitted odd h write B=2^bitlength(h), the short period for b. One period contributes B+2^(bitlength(h)−popcount(h)), namely an odd factor 2^popcount(h)+1 times a power of two. Choose the first odd prime q_h not dividing m or 2^popcount(h)+1. At the aligned period boundaries the step is nonzero mod q_h, so n<B(q_h−1) is necessary. This gives a finite explicit cutoff for all m even if 5 or 7 divides m; exact smaller bounds can be obtained by screening every phase inside each period. As in the [aligned four-gap atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/eb4f49dee6259c58198e59adad9c59e1dc0ca41f/abstract-concepts/gilbreath-aligned-four-gap-mass-wheel-invariant.md), the block mass and inside visits are separate tests.

A short verification of the residues:
```js
function seen(n,h,p){
 let z=0; const S=new Set([0]);
 for(let i=0;i<n;i++){z=(z+1+Number((i&h)===h))%p;S.add(z)}
 return S.size;
}
if(seen(5,1,5)!==5 || seen(11,3,7)!==7 ||
   seen(5,1,7)===7 || seen(51,3,5)!==4)throw Error("wheel");
```
