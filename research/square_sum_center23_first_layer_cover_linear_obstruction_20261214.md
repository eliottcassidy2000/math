# Layer one misses linearly many actual center-23 conflicts

For center 23 there are Ω(M) distinct square-sum port conflicts through root height M that have **no layer-one label on any primitive Pythagorean tangent**, in either orientation. Among them are Ω(M/(log M)^(2/5)) vertex-disjoint conflicts. Thus even allowing the entire unbounded Berggren tree, its layer-one edges cannot cover the physical graph up to an o(M) error. This does not contradict the [critical-depth cover](https://github.com/eliottcassidy2000/math/blob/a59e6b6442f7c5b65e36be90d519d328ec00927f/research/square_sum_every_physical_edge_has_a_low_pythagorean_layer_20261214.md), which lets the layer vary.

## The residue obstruction for every tangent

Let x²+y²−z²=46. Modulo 4 gives x,y odd and z even. Any primitive Pythagorean direction (a,b,h) has, up to swapping legs, residues modulo 8 of the form
```
(a,b,h)=(±1,0,1) or (±3,4,5).
```
Indeed in the half-angle parameters one of the two coprime opposite-parity parameters is even, with square 0 or 4 mod 8. For the first type, k=hz−ax−by is z±x mod 8. For the second, 5z≡z (z even), 4y≡4 (y odd), and 4±3x≡∓x (x odd), so the same conclusion holds. Swapping legs gives z±y. Consequently every layer is in
```
{ z+x, z−x, z+y, z−y } mod 8.
```
In particular any edge with x≡3, y≡5, z≡2 mod 8 has layers only 5 or 7 mod 8. This takes the [single-edge inverse Pell obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/9c5b312d58564489d1d2069f174167f9571f1b65/abstract-concepts/square-sum-pythagorean-tangent-pell-orbits.md) and keeps the entire obstructed residue fiber, not just its first example.

## Populate it by composite gaps

Set X=floor(M/42). Choose a gap d in [X/20,X/16] with d≡5 mod 8 and a²≡46 mod d. For each named square root modulo d, choose a∈[X,2X] with that residue and a≡3 mod 8. The root lift is one residue modulo 8d, so the interval contains at least one lift. Put
```
b=(a²−46−d²)/(2d),   z=b+d.
```
Then b is integral and 7X<b≤42X for large X. Moreover a²−46≡11 mod 16, d²≡9 mod 16; the equality 2db≡2 mod 16 forces b≡5 mod 8 because d≡5 mod 8. Thus z≡2 mod 8. Different pairs (a,d) give different unordered edges since their shores are disjoint and the positive z and gap d are recoverable.

Writing ρ(d) for the number of square roots of 46 mod odd d, we have
```
Σ_(d≤T,d≡5 mod 8) ρ(d) = (κ/4)T + O(√T log(2T)),
κ=2 L(1,χ_184)/(3ζ(2)).
```
For the principal class character this is the [untwisted layer average](https://github.com/eliottcassidy2000/math/blob/9dab423a0e32afc849d55aa9427b06fc18480a46/research/square_sum_center23_growing_parabolic_band_count_20261214.md). For a nonprincipal character ψ mod 8 the twisted series is L(s,ψ)L(s,ψχ_184)/L(2s,ψ²), by the same local factors (the characters vanish at 2). Both numerator characters are nonprincipal because ψ cannot cancel the conductor factor 23 of χ_184. Their bounded partial sums give O(√T) for the convolution by the elementary hyperbola decomposition. Expanding the reciprocal denominator on squares costs O(√T log(2T)). Averaging the four characters gives the claimed positive main term. Thus the gap interval supplies Ω(M) actual edges in this fiber.

Finally the incident divisors on the left are d=z−b in [X/20,X/16] and those on the right are z−a in a fixed-ratio interval [5X,43X]. The [two-shore clustered-divisor moment and degree pruning](https://github.com/eliottcassidy2000/math/blob/81e248d9c83de660ea84bd35066c9bd6bcd55873/research/square_sum_fixed_center_conflict_matching_log_exponent_20261214.md) therefore applies with the same exponent 2/5. Counting labelled tangent orbits and counting covered physical conflicts are different operations even at leading order.

## Replay

Tested a finite gap slice at X=1200, including both orientations and all opposite-parity half-angle parameters modulo 8.

```js
const X=1200,A=new Set();for(let d=Math.ceil(X/20);d<=X/16;d++)if(d%8===5)
for(let a=X+((3-X)%8+8)%8;a<=2*X;a+=8)if((a*a-46)%d===0){
 const b=(a*a-46-d*d)/(2*d),z=b+d,key=a+":"+b;
 if(!Number.isInteger(b)||b%8!==5||z%8!==2||b<7*X||b>42*X||A.has(key))throw Error([a,b,z,d]);
 A.add(key);
 for(let p=0;p<8;p++)for(let q=0;q<8;q++)if((p+q)%2===1)for(const [x,y] of [[a,b],[b,a]]){
  const k=(p*p+q*q)*z-(p*p-q*q)*x-2*p*q*y;
  if((k%8+8)%8===1)throw Error("layer one");
 }
}
console.log({conflicts:A.size});
```
