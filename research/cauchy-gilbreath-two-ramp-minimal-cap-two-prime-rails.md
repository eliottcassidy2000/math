# The near-minimum two-ramp cap lies on exactly two prime rails

At depth n=2^k−1 (k≥4), [Shannon's two triangular ramps](https://github.com/eliottcassidy2000/math/blob/7ed7ac0f6736ac1a83a610729d5cee0e3ec08589/research/shannon-gilbreath-triangular-ramp-infinite-admissible-unit-deficit.md) around H,H−1,H attain endpoint score (n−3)/2. [Weil's exact wheel theorem](https://github.com/eliottcassidy2000/math/blob/4f36103188faece6a839847d4ea1e55b88159335/research/weil-gilbreath-triangular-ramps-linear-cap-and-exact-wheel.md) gives H=n+o(n) by constructing a sufficient prime progression. Near the geometric lower cap, **every** admissible H in this chart must use one of just two prime rails.

Write Q=12H−5. In the interval
```
n−2 ≤ H ≤ (13n+5)/12,
```
the template at the stated endpoint score is all-prime-admissible exactly when it passes the small-prime table and either:

* H≡4 mod 5 and Q itself is prime (its progression mod 60 is 43);
* H≡0 mod 5 and Q/5 is prime (its progression mod 12 is 11).

This is not a prime-adjacency criterion. It classifies the cap parameter that makes the *given gap template* pass the wheel.

## Proof

The endpoint gap values are L=(n−1)/2 and R=(n−3)/2. For the endpoint score to be R we need H≥L+R=n−2; this also suffices geometrically. At these H the first difference row still has just the two high marks at the same positions, so the apex remains H−2, including the boundary caps not needed in the original construction. The full quadratic offset images and the saturated small-prime table in Weil's proof are unchanged: the proof of the wheel test depends on the offsets and ramp lengths, not on the stronger H>2L. Use the permitted H residues
```
p =  3: 0,2        p =  5: 0,4       p =  7: 0,4,6
p = 11: 0,1,3,4,6,7,8,9,10          p = 13: all except 9 .
```

Since Q≡3 mod 4, some prime p≡3 mod 4 divides it to odd exponent. The small table rules out p=3,7,11 as divisors of Q: modulo 3 Q is 1, while 7|Q would require H≡1 mod 7 and 11|Q would require H≡5 mod 11. Every other p≡3 mod 4 up through n is the exact obstruction in Weil's theorem, so p>n. Now Q≤13n forces Q/p<13. All prime factors of the odd cofactor Q/p must be 1 mod 4: its primes are <13, and its possible 3 mod 4 factors were already excluded. The only possibilities are 1 and 5. Conversely either rail and the small table give no forbidden prime, since the prime quotient in either rail exceeds n even at H=n−2 (n≥15).

Thus reducing Weil's o(n) cap overhead to any specific sublinear window in this chart is equivalent to finding a prime on at least one of these two filtered rails in the corresponding affine image of that window. This is a local reduction, not a claim that either rail always yields a fixed or logarithmic overhead. For n=255 the first cap in the strip is H=270 (overhead 17 above n−2, rail Q/5=647); for n=511 it is H=510 (overhead 1, rail Q/5=1223).

```js
const ps=[3,5,7,11,13],ok=[[0,2],[0,4],[0,4,6],[0,1,3,4,6,7,8,9,10],[0,1,2,3,4,5,6,7,8,10,11,12]];
function prime(p){if(p<2)return false;for(let j=2;j*j<=p;j++)if(p%j===0)return false;return true}
function rail(H){if(!ps.every((p,i)=>ok[i].includes(H%p)))return 0;
 const u=H%5?1:5;return prime((12*H-5)/u)?u:0;
}
const rows=[];for(let k=4;k<=22;k++){
 const n=2**k-1;let H=n-2;while(12*H-5<=13*n&&!rail(H))H++;
 if(12*H-5<=13*n) rows.push([k,n,H-(n-2),rail(H),(12*H-5)/rail(H)]);
}
if(!rows.some(r=>r.join()==="8,255,17,5,647")||!rows.some(r=>r.join()==="9,511,1,5,1223"))throw Error("check");
```

Compare [the exact dyadic cap cliff](https://github.com/eliottcassidy2000/math/blob/9a91907237de88178bfe6ede4f3369beab9987d1/research/cauchy-gilbreath-fixed-cap-top-height-exact-wheel.md), which counts residue classes, and the [empirical cap clock](https://github.com/eliottcassidy2000/math/blob/9a9ceb5711f32b416d0ff3db17b5ed68a782627b/research/cauchy-gilbreath-cap-hazard-left-edge-empirical-clock.md), which separates exact local data from an assumed short-interval smoothing.
