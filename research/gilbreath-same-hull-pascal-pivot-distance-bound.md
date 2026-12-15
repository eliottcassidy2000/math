# Localizing the first odd pivot when two Gilbreath hulls agree

The [predetermined dyadic pivot](https://github.com/eliottcassidy2000/math/blob/70842109bcf77870c39acdea7ffbf3ad04fc31d2/research/gilbreath_dyadic_same_channel_predetermined_odd_pivot_20261215.md) ensures some odd prime-coordinate coefficient on a same-channel comparison in every chamber. Its position admits a closed formula whenever the two hulls coincide.

After translating the common left endpoint to zero, use edges of gaps l≠l' at depths d,d', with d+l=d'+l'. Assume l>l' and set Δ=l−l' and K=d+1. In the binary coefficient polynomial factor (1+z)^K:
```
P+P'=(1+z)^K [1+z^l+(1+z)^Δ(1+z^l')].
```
Put h=2^v₂(Δ). The first nonzero term of (1+z)^Δ−1 is z^h, by Frobenius and the odd residual exponent. If l'≠h, the first nonzero term of the bracket is at j=min(h,l'), since the remaining product terms occur later. If l'=h, use the identity
```
  1+z^(Δ+h) + (1+z)^(Δ+h).
```
Indeed 1+z^h=(1+z)^h. If l=Δ+h is a power of two, the comparison is the known structural parity collision. Otherwise the first nonzero index is 2^v₂(l). Multiplication by (1+z)^K does not change the first nonzero index, and the full polynomial is reciprocal about the common right endpoint, so that same j is the distance to the last odd pivot.

Since Δ≤D, h≤D. In the exceptional l'=h case with l not a power of two, 2^v₂(l)≤l/3=(Δ+h)/3≤2D/3. Thus every distinct same-channel pair with a common hull has an odd pivot inside *both* D-site endpoint collars (the two pivots may coincide). Both are interior; neither is the left anchor. This localizes the site an analyst must vary. It is a finite parity result, not a narrower one-site piece count or a bound on actual prime-gap magnitudes.
