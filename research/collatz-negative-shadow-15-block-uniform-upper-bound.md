# A uniform negative-shadow block: 15 odd steps cost at most 35 shortcuts

The [first-spill optimization](https://github.com/eliottcassidy2000/math/blob/a7ab8a1fe0b38553e66cd0b6ef25a915e6d0f750/research/collatz-first-spill-exact-odd-budget-negative-tree-optimization.md) reduces the cost to L(h), the least shortcut length of h odd inverses starting at −2. Here is a bounded-state certificate that can be repeated at *every* ternary unit, including eventual states far outside the starting census.

In positive magnitudes an odd inverse block sends x to (2^a x+1)/3. Allow a=1,3,5 if x≡1 mod 3 and a=2,4,6 if x≡2. Keep the child a ternary unit. Among the three exponents, exactly one leads to a nonunit since 4 has order 3 mod 9. For each remaining-length h, the optimal *restricted* cost depends on x mod 3^(h+1): changing x by that modulus changes the child by a multiple of 3^h. The recurrence takes a plus the cost at the child, with nonunit states discarded, including at the final boundary. Keeping that one boundary digit is what permits composition, as in the [Gilbreath first-turn boundary](https://github.com/eliottcassidy2000/math/blob/da1746111fdf65659b9ef683b8d210bde0ade93e/research/gilbreath-cap-three-first-turn-pascal-kernel.md); the two recurrences themselves are different.

The uniform bound at h=15 is 35. These finite local policies concatenate without a new hypothesis, so L(h) ≤ (7/3)h+O(1). For the smallest height at odd depth h, the signed harmonic-product comparison in the cited spill note gives N_min(h) ≤ (2^(7/3)/3)^h times a polynomial in h. Hence the optimal eventual first-spill budget is at most [2+(5/3)/log₂(3/2)]k+O(1), by inserting the length bound into (2/3)^d 2^L < 8^k with h=2k−1. This is an existence bound on guarded families, not the sharp growth rate or a bound covering all starting seeds.

```js
function worst(H){
 let f=new Uint8Array(3).fill(250);f[1]=f[2]=0;let report=[];
 for(let h=1;h<=H;h++){
   const m=f.length,g=new Uint8Array(3*m).fill(250);let mx=0;
   for(let x=1;x<g.length;x++)if(x%3){let l=x%3===1?1:2;
     for(let a=l;a<=l+4;a+=2){let y=((2**a*x+1)/3)%m;g[x]=Math.min(g[x],a+f[y]);}
     mx=Math.max(mx,g[x]);
   }
   report.push([h,mx,g[2]]);f=g;
 }
 return report;
}
const a=worst(15);
if(a.map(t=>t[1]).join()!=="4,7,10,12,14,17,19,21,23,25,27,29,31,33,35")throw Error("table");
```
