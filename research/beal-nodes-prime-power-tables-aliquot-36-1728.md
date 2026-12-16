# Beal's four node counts in odd multiplication tables, with an aliquot and level-four comparison

This takes the four expressions p−2,p+2,p,p+4 as **counts of compatible reports**, not as four points on a sphere. It combines the [node-count formula](https://github.com/eliottcassidy2000/math/blob/24362bdf8dc5bafd61294cb1943236de2b76e0a5/research/beal-joint-cover-node-frobenius-and-octal-point-count.md), the [archived sphere basepoints](https://github.com/eliottcassidy2000/math/blob/2c3e5c37b5812adf18001bb3223dc24ccd6940a6/05-knowledge/results/harmonic_sphere_corner_tetrahedron_20261207/README.md), the [odd-table carry seam](https://github.com/eliottcassidy2000/math/blob/2c3e5c37b5812adf18001bb3223dc24ccd6940a6/research/collatz-two-sided-odd-tables-one-bit-seam-eighth-density.md), and the [aliquot factor-pair audit](https://github.com/eliottcassidy2000/math/blob/2c3e5c37b5812adf18001bb3223dc24ccd6940a6/05-knowledge/results/aliquot_divisor_overlap_20261028/THEORY.md).

## 1. The octal count has an exact prime-power lift

Call the joint curve C: (1+d)^4(x−1)^2+64d(1−d)^2x=0 in P¹×P¹. At an odd prime p put r=2+χ_p(2), the number of rational nodes. All rational nodes are split if χ_p(−1)=+1, and all are nonsplit if that sign is −1. Then, for every e≥1,
```
p≡1 mod 4:  #C(Z/p^e) = p^(e−1) [p+1+r((e−1)(p−1)−1)].
p≡3 mod 4:  #C(Z/p^e) = p^(e−1) [p+1+r·p^(1_(e even))].
```
At e=1 these are the four supplied offsets. Over any odd modulus the answer is the product of these local counts by CRT. This counts projective reports over a ring (primitive homogeneous pairs up to units), not actual lifts to the original U-coordinate.

**Proof.** Smooth rational points each lift p^(e−1) ways. Their initial number is p+1−2r in the split case or p+1 in the nonsplit case, from normalizing. For a node take a p-adic lift c of its d-value. The leading x coefficient (1+d)^4 is a unit near that node. Completing the square uses the numerator discriminant
```
−256 d (1−d)^2(d²−6d+1)^2.
```
The product (1−d)(d²−6d+1) has a simple zero at c, so it is a local coordinate. The unit factor −256d differs from its value at c by a unit square near the node, by Hensel. Since c is a nonzero square there, this is the split crossing ab=0 for χ_p(−1)=+1 and a nonsplit quadratic norm otherwise. Restrict the coordinates to pZ/p^e to count lifts of the node itself.

At a split node, count the zero-product cells of the odd multiplication table. For each v_p(a)=j with 1≤j<e, there are (p−1)p^(e−j−1) choices of a and p^j solutions for b before excluding b units. The last and a=0 strata give exactly p^(e−1)[1+(e−1)(p−1)] after retaining only nonunit a,b. Equivalently start from all zero products p^(e−1)[p+e(p−1)] and remove the two disjoint unit-axis sets. At a nonsplit node, the norm has valuation exactly twice min(v_p(a),v_p(b)), so the solutions are both divisible by p^ceil(e/2), with p^(2 floor(e/2)) choices. Add the smooth contribution.

This separates three notions: a rational map's [0:0] basepoint lacks even a single intrinsic value, a node is a legitimate single *report* with two geometric branches, and a ring may have many congruence solutions without either branch lifting separately. For the third effect, a=b=p^ceil(e/2) can give ab=0 mod p^e without either factor vanishing mod p^e (when e≥2). In the Collatz table work a carry keeps the integer recovery honest; here valuations of the two factors keep the cover recovery honest. For instance at e=2 a split and a nonsplit node each have p² local reports, despite having two versus zero rational normalization points above the original node. At larger e the split contribution grows linearly after the smooth p^(e−1) normalization, whereas the nonsplit contribution alternates between 1 and p. Thus the octal class is not the entire story at higher precision.

## 2. The two terms of 13/20 admit a literal but different aliquot read

In the [Beal preprint §4.2](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Beals-conjecture-and-primes-of-order-three-December-14-2026/paper.pdf#page=15), 1/2 is the contribution of the u,2u pair on [1,2). The fourth-scale slot only appears on [1,5/4), mass 1/5 under du/u². Its two pairs with the lower slots have combined weight (2+1)/4, hence 3/20. This is weighted pair overlap, not a full divisor sum.

The proper divisors of 20 are {1,2,4,5,10}. The only subset summing to 13 is {1,2,10}: including 10 leaves 3, while excluding 10 yields at most 12. Thus the spectral split has an exact second reading as 10/20+(1+2)/20. It is a **marked proper-divisor subtotal**, not s(20)/20, which is 22/20. For every multiplier m, the marked proper divisors {m,2m,10m} in 20m preserve the same normalized subtotal, even though the full aliquot ratio no longer generally agrees. This is the same distinction between a marked overlap and the entire carrier. The retained terms also split between two dyadic valuation levels in 20 itself (1 odd; 2 and 10 exactly once even), unlike the frequency slots. The equality of subtotals is not an identification of the two measures.

## 3. A literal 36–1728 bridge, and the divisor the group misses

The [12-sheet Beal cover](https://github.com/eliottcassidy2000/abstract-structures/blob/d1322df063b78ef79b4a1061012080bf37839e7f/concepts/pair-of-pants/beal-fourfold-cover-kummer-monodromy-paley-nine.md) has geometric monodromy F₉⋊C₄, with the quarter-turn acting irreducibly on the two F₃ coordinates. The same group is intrinsic to a **different cover on the j=1728 curve** E:y²=x³−x. Its origin-preserving automorphism ι(x,y)=(−x,iy) has ι²=−1. On E[3] it has minimal polynomial T²+1, irreducible over F₃, hence E[3] is one copy of F₉ on which ι is multiplication by i.

Compose [3]:E→E with the quotient x²:E→P¹. This map has degree 9·4=36; translations by E[3] and the quarter-turn give all 36 deck transformations. So its group is literally the Beal group. But it is *not* the Beal cover: the elliptic realization has genus one and branching (4,4,2), at x²=0,∞,1. The Beal normal closure has genus four and branching (4,4,3). The different third inertia order accounts for the difference in genus by Riemann–Hurwitz. The constant 1728 is the j-value of the elliptic model, not the order of its group.

An aliquot version detects the information lost by the scalar 36. Its proper divisors sum to 55; if a divisor is retained only when a subgroup of that order exists, the subtotal is 43. **Order 12 is the only omitted divisor.** A subgroup of order 12 would meet F₉ in a line of order 3 and map onto C₄, forcing that line to be invariant under an irreducible quarter-turn. Orders 1,2,3,4,6,9,18 do occur: use a line of translations, that line with −1, a full translation group with or without −1, and the cyclic stabilizers. Thus the divisor shape does not recover the actual subgroup register, just as the aliquot sum does not recover the factor-pair marks. Ordinary arithmetic still gives s(36)=55 and s(1728)=3352, not the geometric relationship on their own.

### Finite replay of the node formula
```js
for (const p of [3,5,7,17]) for(let e=1;e<=(p<17?3:2);e++){
  const q=p**e, Q=BigInt(q), points=[];
  for(let n=0;n<q;n++)points.push([BigInt(n),1n]);
  for(let n=0;n<q;n+=p)points.push([1n,BigInt(n)]);
  let count=0;
  for(const [a,b] of points)for(const [x,y] of points)
    if(((a+b)**4n*(x-y)**2n+64n*a*b*(a-b)**2n*x*y)%Q===0n)count++;
  const has2=Array.from({length:p},(_,i)=>i*i%p).includes(2);
  const r=has2?3:1;
  const want=p**(e-1)*(p+1+r*(p%4===1?(e-1)*(p-1)-1:(e%2===0?p:1)));
  if(count!==want)throw Error([p,e,count,want]);
}
```
