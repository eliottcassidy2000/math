# Exact global maximum of the five-symbol span-pinned exit fibers

For positive half-gaps in {1,2,3,4,5}, let the data be the pinned sum and the full left exit vector. The maximum fiber at length n=l+1 is exactly
`(T_l+1)/2, where T_l=[x^l](1+x+x²)^l.`
At n=1 read this as 1. The [anchored odd fiber](https://github.com/eliottcassidy2000/math/blob/a25a0db08d6dbd1242e168e7d3bf80c532ecdcdc/research/weil-gilbreath-five-symbol-fiber-unique-span-and-half-trinomial.md) attains it for all lengths, so this settles the global question left open by the [five-symbol growth census](https://github.com/eliottcassidy2000/math/blob/eba56778f4c4cea0ce1b5fa397ec481f947af51c/research/riemann-gilbreath-five-symbol-exit-fiber-ternary-growth.md).

## At most two ways to spend a fixed two-slot sum

The exit parity fixes the parity at every original position by triangular Pascal inversion, and the first exit fixes the first gap. Ignore the n<=2 injective cases. For fixed data, except for cases handled separately below, choose two free positions with at most four allowed pairs in total and with each pair sum occurring at most twice. Each other slot has at most three possible values in a fixed parity class. After subtracting its minimum and dividing by 2, its counting series is bounded coefficientwise by P=1+x+x². Thus the entire fiber is at most
`2T_(l−2)+2U_(l−2)`, where U_r=[x^(r+1)]P^r.
Indeed the four shifts carry no more than two copies of any target coefficient; the symmetric unimodal trinomial row has largest coefficient T_r and second-highest distinct-position coefficient U_r. Unimodality follows by convolving with three consecutive ones: in centered coordinates the new adjacent difference at j>=0 is c_(j−1)−c_(j+2)>=0.

Here is the case split proving the claimed two-slot restriction:
- If at least two free sites are even, take any two. Each has the options 2 and 4.
- If exactly one free site is even and the second gap is odd, use the even site and the second gap. Its known distance to the first gap fixes at most two possibilities.
- If the first gap is odd and the only free even site is the second, use sites two and three. Conditional on gap 2, the right edge there has drivers (b, |b−a|), for first gap a odd and second gap b even. On the possible third gaps 1,3,5, the first fold through b produces values 1 and 3 (possibly repeated); the next driver is odd and cannot identify heights 1 and 3, whose midpoint is even. So for each b there are at most two admissible third gaps; for a fixed two-slot sum, each b contributes at most one pair.

Separate cases:
- If the first gap and the only free even gap are the first two, their known absolute difference fixes the second gap: 2 and 4 give distinct distances to the fixed first even gap. The bound is T_(l−1), less than or equal to the anchored maximum.
- If all gaps are odd, scale the gaps to (w−1)/2 in {0,1,2}. The original data determine the full scaled left diagonal (scale all noninitial differences by 1/2). Its parity fixes which slots equal 1. The remaining free slots have two choices, so their pinned fiber is bounded by the central binomial coefficient with l trials. The anchored fiber includes every binary u word, hence exceeds or equals that bound.
- If just the first gap is even, it is 2 or 4. The anchored theorem covers 2 and the substitution w↦6−w covers 4, preserving all noninitial exits and reflecting the total span.

## Comparing the trinomial coefficients

For l=2,...,9 the exact small inequality `4(T_(l−2)+U_(l−2))<=T_l+1` follows from these triples (l; T_(l−2),U_(l−2),T_l):
```
2; 1,0,3      3; 1,1,7      4; 3,2,19      5; 7,6,51
6; 19,16,141  7; 51,45,393  8; 141,126,1107 9; 393,357,3139
```
At l=10 and above, it suffices that T_l>=8T_(l−2), since U<=T. Check l=10 directly. For l>=11 use
`n T_n=(2n−1)T_(n−1)+3(n−1)T_(n−2)` and T_n<=3T_(n−1).
The recurrence follows from the series (1−2z−3z²)^(-1/2), obtained by taking the constant term in x of 1/(1−z(1+x+x^(-1))). Consequently T_n/T_(n−1)>=3−2/n; for l>=11, T_(l−1)/T_(l−2)>=14/5 and the recurrence gives T_l/T_(l−2)>=43/5−29/(5l)>8. Finally T_(l−1)<=(T_l+1)/2 also follows directly from the anchored generating function: its coefficient at h=l includes the central term of P^(l−1), plus only nonnegative terms.

This pins an integer fiber of the [terminal quotient](https://github.com/eliottcassidy2000/math/blob/1fa1a40a3e3bb40cba6d1f73f0ca3d90b2718046/research/shannon-gilbreath-exact-terminal-quotient-span-semiring.md). The upper bound uses only parity and two named local crossings; the lower bound uses the complete left boundary, not just a match of parity or total. No prime generation or prime-gap bound is claimed.

```js
let c=[1n],rows=[c];
for(let i=1;i<=30;i++){
 let d=Array(c.length+2).fill(0n);
 for(let j=0;j<c.length;j++)for(let k=0;k<3;k++)d[j+k]+=c[j];
 rows.push(c=d);
}
for(let l=2;l<=30;l++){
 const r=l-2, T=rows[l][l],U=rows[r][r+1]??0n;
 if(4n*(rows[r][r]+U)>T+1n)throw Error("upper "+l);
}
```
