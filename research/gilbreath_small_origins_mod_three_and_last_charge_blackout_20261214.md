# Small raw origins: the mod-three first charge meets the Rule 90 last charge

Use the half-gap tape of consecutive odd primes starting at 3, so the first entries are 1,1,2. The orange threshold is 2. Trace an orange wall cell backwards by retaining the larger parent at every fold, and then view that route forward from its raw origin. A step subtracts the skipped sibling height from the retained height. The following exclusions concern every width and every possible originating gap of the stated height, not just a stationary rib.

## Convert the last positive charge into a wall blackout

On a finite row, any specified route from its apex back to that row gives a signed triangular basis: use the terminal top entry and the skipped-sibling heights instead of the top tape. In the step restoring the removed extreme site, the latter appears in its sibling read with coefficient ±1 once the signs in the actual triangle have been chosen. Even at a tie choose either sign. Back-substitution therefore preserves the gcd of the supplied values and of the entire row. In particular, if the route from depth d to the wall begins at height h and skips only zero siblings, **the entire row d is divisible by h**.

Separately, the left edge at depths d,d+1,…,N for an N-deep wall prefix is another signed triangular basis for row d: the depth-j left reading has leading coefficient ±1 at its rightmost top input. Hence
`gcd(row d) = gcd(left-wall heights from d through N)`.
For h even the necessary condition says that the black/white wall has no black (odd) entry anywhere from d through N. At a first orange wall cell of height h≥2, all older wall heights belong to {0,1}, so this conclusion actually says that all wall heights from d through N−1 are zero, even when h is odd. Thus the last positive sibling must be paid *after* every prior wall 1, or in the step entering the next row. No scan of the moving source is needed for this timing restriction. The certificate is necessary, not sufficient: the divisibility criterion does not force the remaining siblings actually to vanish.

## Every raw origin of height at most four is excluded

The wall cells before depth two are 1 and 0. At any later wall depth:

- Heights 0 and 1 cannot grow along a chosen larger-parent route. Height 2 must spend a positive amount on its first step because every raw half-gap is positive, so it cannot remain orange.
- Height 3 must skip a 1 immediately, leaving height 2 and no budget thereafter. But row one contains an odd entry: |2−1|=1 from the fixed initial 1,1,2. The last-charge criterion contradicts such a suffix.
- Height 4 **cannot** skip a raw 1. The adjacent half-gaps (4,1) or (1,4) would give prime offsets (0,8,10) or (0,2,10), exhausting classes modulo 3. The only possible exception starts at 3 and is not the actual initial pair (1,1). Its first toll is therefore at least 2; retaining orange forces exactly 2 and a zero-toll suffix from height 2. The same odd entry in row one contradicts that route.

The mod-three obstruction is a restriction on arithmetic placement of the first positive charge, not on the later parity cone alone.

## Height five: only three shallow types survive

For wall depth at least three, a raw 5 with an orange descendant first needs a toll ≤3. The raw neighboring 2 is forbidden by the same mod-three test (half-gaps 5 and 2 both equal 2 mod 3); a first toll of 3 leaves even 2 with a zero suffix, already forbidden by row one. Thus the first toll is exactly 1.

A zero second toll would require two adjacent 1s or two adjacent 5s on the raw row, since it compares one of the first two inputs to the next new one. Each pair exhausts the classes mod 3; the only possible beginning exception, the actual (1,1), cannot be next to a raw 5 there because the next gap is 2. A second toll of 2 would leave height 2 and force row two even, but the fixed initial (1,1,2) gives odd row-two entry 1. Therefore the second toll is also 1. Reading the new raw neighbor off the absolute difference gives, up to reversal, **(5,1,2), (4,5,1), (6,5,1)**, with the path using the indicated 5→4→3. For the rest, a final 3 requires all zero siblings; a final 2 requires exactly one height-1 sibling, with its charge entering no earlier than the last zero block of the wall parity tape. If this is the first orange cell, the last-charge blackout sharpens the condition for final 3 too. These are restrictions on a small remaining source tier, not full elimination of height 5.

Connections: [Euler's parity-rise budget](https://github.com/eliottcassidy2000/abstract-structures/blob/d326a42a28101cfa687ecb8b177b8125ced825f2/cards/marked-ray-escape/gilbreath-boundary-residue-rise-budget.md), [unimodular route gcd](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-unimodular-toll-route-gcd.md), [cap-two reset horizons](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-computation/gilbreath-cap-two-no-hidden-cancellation.md) and [cut-shared Rule 90 gluing](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-terminal-cut-common-borrow-register.md). The first gives the exact arithmetic budget, the second supplies the integer inverse, and the reset horizon locates where the charge can still occur on the actual black/white wall.

## Mixed-modulus separator: height five cannot reach an odd orange wall

The final-3 branch above is impossible at **every width**. Its remaining sibling tolls vanish, so the entire second row would be divisible by 3, whereas its leftmost entry is 1. The entire suffix condition is stronger than the parity-only route: it uses modulus 3 on the height-3 branch itself. Thus an orange wall cell of odd height needs a raw origin of at least 6.

For the final-2 branch, let the wall depth be N and s<N be the latest odd depth on the same left wall. Put w=N−s. There is just one charge of 1 after depth two. Let that charge enter row d. All later siblings are zero, so row d is even and d>s. Just before that charge the route still has height 3. Its left index x at depth d−1 obeys x≤N−(d−1)≤w. All row-two inputs in its ancestor interval [x,x+d−3] are multiples of 3. Any row-two entry q≥w with q≤s−2 and value not divisible by 3 is in that interval (because x≤w and x+d−3≥s−2), and excludes the route. This is an overlap between a modulo-two deadline on the wall and a modulo-three obstruction along its interior.

For example, the actual second-row entry at q=64 is 2. Consequently a height-five origin cannot contribute any orange wall cell when the latest odd wall depth lies within 64 steps and is at least 66. The analogous pairs (permitted trailing width, minimum latest-odd depth) are (8,10), (128,130), (1024,1026), (2048,2050), and (16384,16389). These use only a fixed finite prime prefix, not a census of those later endpoints. No bound on the length of the trailing zero block of the actual wall is established.

```js
const p=[];
for(let x=3;p.length<16400;x+=2){
 let prime=true;
 for(let d=3;d*d<=x;d+=2)if(x%d===0){prime=false;break;}
 if(prime)p.push(x);
}
const D=a=>a.slice(1).map((x,i)=>Math.abs(x-a[i]));
const a=D(D(p.slice(1).map((x,i)=>(x-p[i])/2)));
for(const w of [8,64,128,1024,2048,16384]){
 const q=a.findIndex((x,i)=>i>=w&&x%3!==0);
 console.log({w,q,cell:a[q],latestOddAtLeast:q+2});
}
```

## No fixed prime row eventually lives in a proper multiple lattice

For every fixed depth j≥0 and every modulus m≥2, the actual half-gap row has arbitrarily late entries not divisible by m. It also has arbitrarily late, arbitrarily long intervals all divisible by m. For the second assertion use [Shiu's strings of congruent consecutive primes](https://londmathsoc.onlinelibrary.wiley.com/doi/abs/10.1112/S0024610799007863) with modulus 2m. Arbitrarily long raw intervals divisible by m propagate through any fixed depth (losing j endpoints).

If row j were eventually divisible by m, the consecutive entries of row j−1 would be congruent, because their absolute difference is divisible by m. This would give a constant residue tail. It has to be zero by the long divisible intervals just described. Recurse to row zero: all sufficiently late half-gaps would be divisible by m, and hence all sufficiently late primes would be in a single residue class modulo 2m, contrary to Dirichlet (there are at least two reduced classes). This proves the claim.

Consequently for every fixed W one can compute the height-five even-wall blackout cutoff by searching for an index q≥W with row-two value nonzero modulo 3; the search must terminate. This gives the crossed exclusion for **every fixed trailing white width**, not only the tabulated widths. More generally, a zero-toll plateau of exact height m≥2 supported from row j at lateral coordinate at most W cannot extend to depth j+q or beyond, where q is the first nonmultiple of m in row j at or after W: its ancestral interval necessarily contains q. This bounds an integer plateau in an anchored band by a single nonmultiple, without asserting a rate in W or a bound for moving unanchored bands.
