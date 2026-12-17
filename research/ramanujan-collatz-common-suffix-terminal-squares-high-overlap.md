# Two fixed tapes sharing a suffix have highly overlapping terminal square reads

The [fixed-tape one-read law](https://github.com/eliottcassidy2000/math/blob/050b0c0a40044c50b75cbc879a8f59def72b71d9/research/ramanujan-collatz-fixed-reverse-tape-terminal-spill-density.md) gives 1/6 on a full dyadic terminal cylinder. The [general two-read formula](https://github.com/eliottcassidy2000/math/blob/99c08cae5db8c7103afe5b9ac1ea04f6ae36d12f/research/hardy-collatz-two-dyadic-square-reads-constant-case-density.md) allows arbitrary relative slope classes and root separation. **For two fixed tapes reaching the same landing and sharing their last r≥7 inverse moves, their full-disk joint terminal rate is at least 5/32**, not near the product 1/36. In particular, given that either tape passes, the other passes with probability at least 15/16. This applies only when the two legality conditions retain the same full dyadic disk, and it is not a claim of integer square joins.

## Root offset pinned by the common suffix

On the terminal cylinder write x=x₀+4uz with z uniform and u odd. For an inverse tape of length L and q odd moves, its raw square read divided by four is affine in z with slope u(1+2^L/3^q). For L≥r≥7 the factor 1+2^L/3^q is a square in Z₂, so the two slopes share their square class. On the same z the two raw sums are congruent modulo 2^r: the common final inverse suffix acts on any preceding value v as (2^r v+c_s)/3^(q_s), with the same c_s and q_s. Their normalized affine functions are therefore congruent modulo 2^(r−2), so (their slopes are units) their roots differ by a multiple of 2^(r−2). Let one normalized affine read itself be the uniform variable X. The other becomes a square-unit multiple of X−δ with v₂(δ)≥r−2.

This is where retaining a common suffix changes the result: the absolute height of the carry does not control the overlap; the common low digits of the two affine maps do.

## Explicit square autocorrelation

Put J(d)=P(X and X−d are squares) on Z₂. It is symmetric in d. For odd d, J(d)=1/96 if d=±1 mod 8, and 1/32 if d=±3 mod 8. To see it, exactly one of the two squares is odd. Symmetry lets us choose the sign of d so d=1 mod 4. Then X is the odd one, hence 1 mod 8, and X−d=4v. The allowed parity of v is even if d=1 mod 8 and odd if d=5 mod 8. Even squares have mass 1/24 in Z₂ and odd squares mass 1/8; the factor from division by four is 1/4.

For d=2 mod 4 there is no overlap. For d=4 mod 8, odd squares at both endpoints are impossible and J(4d′)=J(d′)/4. For 8 dividing d, both endpoints pass together on the entire unit-square class, and the remaining passing case has X and X−d divisible by four. Thus
`J(d)=1/8+J(d/4)/4` when 8 divides d.
Iterate. With h=v₂(d) and d₀=d/2^h odd:
- If h is odd, J(d)=1/6−1/(3·2^h).
- If h≥2 is even, J(d)=1/6−c/(96·2^h), with c=63 for d₀=±1 mod 8 and c=61 for d₀=±3 mod 8.
- If d=0, J=1/6.

For h≥5 the worst case is h=5 with J=5/32: the largest possible loss at h≥6 is 63/(96·64)<1/96, the loss at h=5. Divide by 1/6 for the 15/16 conditional bound. These are dyadic guard bounds; the extremal class of root offsets need not occur for integral tapes of a prescribed length or count.

## Check against the constant-case formula

In the linked Hardy replay, `mass(1,1,0,0,delta)` is exactly J. Append:

```js
for(let h=0;h<12;h++)for(let u of [1,3,5,7]){
 const a=u===1||u===7, d=u*2**h;
 const want=h===0?(a?1:3)/96:h%2?1/6-1/(3*2**h):1/6-(a?63:61)/(96*2**h);
 if(Math.abs(mass(1,1,0,0,d)-want)>1e-13)throw Error([h,u]);
}
```
