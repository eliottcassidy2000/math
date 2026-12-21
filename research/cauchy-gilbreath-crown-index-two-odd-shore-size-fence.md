# Index-two exact-two cyclic crowns: the odd shore bounds the even shore

This is a formal crown result, not a constraint on consecutive prime gaps. I use the same convention as the [cyclic census through 31](https://github.com/eliottcassidy2000/math/blob/aad17c5b5700a53d9a1f6fe9cc28e79124e338da/research/gilbreath-cyclic-exact-two-crown-prime-obstructions-through31.md): for two disjoint nonempty subsets of C_p, their reflected cross-convolution is 2(J−δ₀), where J is the all-ones array.

**Theorem.** Suppose p is a prime with ord_p(2)=(p−1)/2 odd. Write b for the odd shore size and a for the even one. Necessarily
- b≡3 (mod 4), a≡4 (mod 16);
- ab=2(p−1), a+b≤p, and a≤b+1;
- if p>7, then a≥20.

In particular the test rules out p=71,79,103,167,199,239 and every index-two-odd prime below 191 other than 7. It also rules out 263,359,367,383,463,479,487. At 191 the pair (a,b)=(20,19) passes this size test; no existence there is asserted.

**Proof.** Since 2 is a quadratic residue and p≡3 mod 4, p≡7 mod 8. Thus v₂(ab)=2 by augmentation, giving exactly one odd shore. Call the odd shore O and the even shore V and orient the difference equation O⁻*V=2(J−δ₀); reflecting the roles does not change its right side.

The two nontrivial cyclotomic factors mod 2 are interchanged by exponent negation. Each proper binary shore is nonzero modulo at least one of the factors: a binary mask of degree at most p−1 divisible by both would be either zero or Φ_p. Since the cross-convolution vanishes in characteristic 2, each shore must vanish at exactly one factor. Consequently O⁻*O mod 2 has every nontrivial Fourier coefficient zero. Its augmentation is odd, so O⁻*O is J mod 2. In plain terms, **every nonzero difference occurs an odd number of times in O.** In V the corresponding counts are even. Pair each difference with its negative; b(b−1) ≡ p−1 ≡2 mod 4, hence b≡3 mod 4. Then ab/4=(p−1)/2≡3 mod 4 gives a/4≡1 mod 4.

Write the exact odd autocorrelation as O⁻*O=(b−1)δ₀+J+2E. All entries of E are nonnegative integers, including E(0)=0. Multiply the original cross-convolution identity by O, yielding
```
(b−1)V + 2 E*V = (2b−a)J − 2O.
```
On an occupied even-shore site the left side is at least b−1 and the right side is 2b−a by disjointness. This is a≤b+1. In the equality case E*V vanishes on V, so a nonzero difference that occurs at least three times in O cannot occur even once in V. This extra test is available for (20,19) without solving for an entire opposite shore.

If a=4 the [four-point seven-subgroup obstruction](https://github.com/eliottcassidy2000/math/blob/6d08987d48679c2546d002bda2ca1380e5db39d8/research/cauchy-gilbreath-crown-four-point-seven-subgroup-obstruction.md) applies to V, whose binary autocorrelation vanishes identically. Thus p=7 or a≥20. As a check, if b(b−1)=p−1 then E=0 and a=2(b−1), so the same inequality forces b≤3 and p=7.

**Replay.** This is a divisor scan, not a binary mask census.
```js
function prime(n) {
  if (n<2) return false;
  for(let d=2;d*d<=n;d++) if(n%d===0) return false;
  return true;
}
function ord2(p) {
  let r=2,k=1;
  while(r!==1) {r=2*r%p;k++}
  return k;
}
for(let p=7;p<500;p+=8) if(prime(p)&&ord2(p)===(p-1)/2) {
  const sizes=[];
  for(let b=3;b< p;b+=4) if(2*(p-1)%b===0) {
    const a=2*(p-1)/b;
    if(a%16===4 && a+b<=p && a<=b+1 && (a>=20||p===7))
      sizes.push([a,b]);
  }
  console.log(p, sizes);
}
```

Archive crosswalk: the [Golay centroid and affine-orbit calculation](https://github.com/eliottcassidy2000/math/blob/80ded4d2d31ea96c8d7f9d1deded57d5d48e9c64/05-knowledge/results/hadamard_golay_centroid_full_linear_stabilizer_20261212.md) supplies the familiar split at 23; here keeping the integral excess after the two binary factors are assigned is decisive. Like the [Zeckendorf sandwich divisor board](https://github.com/eliottcassidy2000/math/blob/80ded4d2d31ea96c8d7f9d1deded57d5d48e9c64/research/erdos-zeckendorf-sandwich-divisor-board-sharp-common-depth.md), this retains the array before summing it: augmentation alone does not see the obstruction at a named occupied site. And like the [pentagon/hexagon tournament analysis](https://github.com/eliottcassidy2000/math/blob/80ded4d2d31ea96c8d7f9d1deded57d5d48e9c64/research/pentagon-hexagon-obstruction-nemenyi-braid-and-tournament-parity.md), the reversal action on retained parity data and the integer feasibility test do separate jobs. The argument requires one cyclic orbit and two index-two-odd factors, and does not constrain arbitrary rectangle covers.
