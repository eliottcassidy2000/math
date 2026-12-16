# Quadratic blocks cut the fixed-depth Gilbreath carry filter

This improves the cell count of the [multitime all-precision cancellation filter](https://github.com/eliottcassidy2000/math/blob/e0936f0611f1ddfc1eee5fcb7a9adb66ecf380fe/research/gilbreath-multitime-carry-early-blindness-all-dyadic-precisions.md) at even orders, with the same maximum depth and aperture. It also gives an exact earliest depth for an odd single-apex two-time read on the h-spaced address grid. These are early-comparison identities on integer tapes, not control of the late correction or Gilbreath's conjecture.

Write E for the forward shift, D=E−1, L=D^h, S=1+E^h and U=E^(h/2), where h≥2 is a power of two. Let T advance by h rows, so T^j applied to x_h means x_((j+1)h). Subtract the actual late inhomogeneous terms, keeping their named positions as in the earlier multitime note; then T^j can be replaced by L^j on x_h. The first slab's correction in x_h is divisible by two. Thus an operator with coefficient divisible by 2^r after this substitution cancels the entire first comparison slab in the undivided read modulo 2^(r+1).

## An even-order filter at the same maximum depth

Set P=S²+4E^h, whose three h-spaced weights are 1,6,1. The mod-four binomial identity gives L=S+2V with V≡U mod 2. Hence
```
L² = S² + 4(SV+V²) ≡ P + 4SU  (mod 8).
```
For order r=2m use (P−T²)^m x_h. Its substituted coefficient is divisible by 2^(2m), and after dividing by 2^(2m) and subtracting the actual late terms its seed read modulo two is
```
U^m S^(m+1) x_0.
```
The remaining seed addresses are given by the binary submasks of m+1, shifted by mh/2. In particular there are exactly two formal seed terms when m+1 is dyadic. There is no claim that the other even orders keep the two seed positions of the earlier filter.

The row at depth (2j+1)h uses at most 2(m−j)+1 cells, totaling **(m+1)²** rather than (2m+1)(m+1) for the original expansion. The maximum depth is still (2m+1)h and the common aperture from seed onward is unchanged. At order two (modulo eight), use **four cells rather than six**, with weights 1,6,1 at h and −1 at 3h. At order six (modulo 128), it is **16 rather than 28**, and again there are just two marked seed bits.

## Two-time earliest depth and exact cost there

Restrict the time-h taps to offsets in hZ and the later row to one apex with an odd coefficient at offset zero. Write its depth as (n+1)h. Cancellation to the stated precision is possible exactly when
```
v₂(n)+1 ≥ r.
```
Indeed every exponent j not divisible by h has v₂(binomial(hn,j))≥v₂(hn)−v₂(j)≥v₂(n)+1 by the relation with binomial(hn−1,j−1). At j=h/2 equality holds because the low binary digits of hn−1 are all one. Thus this non-h-spaced coefficient cannot be reproduced on the middle row unless 2^r divides it. This necessity is not merely formal: the [single early flag construction](https://github.com/eliottcassidy2000/math/blob/4de46c89241d33d92e3065c53ee084587447f88f/research/weil-gilbreath-half-time-carry-exact-kummer-read-budget.md) makes precisely one unit descent at depth h−1; backward nonnegative summation makes the earlier comparisons all zero. It detects the omitted coefficient on an actual absolute-difference array. As [the height audit](https://github.com/eliottcassidy2000/math/blob/77f23e2a1ab4cb664e3aedfcff2e32975f076a27/research/gilbreath-single-early-flag-exact-height-barrier.md) makes explicit, this does not give a lower bound on bounded or consecutive-prime tapes.

At the first possible n=2^(r−1), the coefficient of x_h is forced modulo 2^r to be S^n, whose n+1 h-spaced terms are all nonzero modulo 2^r. Thus n+2 cells are necessary and sufficient at that depth. For n≥2, choose the lift S^n+2^r E^h S^(n−2); for n=1 choose S. To check the seed, expand L^n=(S+2V)^n. Only the first and second binomial terms can survive beyond S^n modulo 2^(r+1), since for j≥3 the valuation of binomial(n,j)2^j is at least r+1. The added lift cancels the second term. Consequently the divided late-subtracted seed is U S^n x_0 = U(1+E^(nh))x_0 modulo two, i.e. **two marked bits** at h/2 and h/2+nh.

Exact integer polynomial multiplication checks both seed identities for h=2,4,8,16,32, with two-time orders 1 through 6 and even orders 2 through 16 (70 checks). The proof is the valuation identity, and no finite testing is used as a substitute. The dictionary move is to factor in the **time** variable before making the signed spatial substitution; a quadratic factor buys two precision digits because the halved spatial residue is separately marked.
