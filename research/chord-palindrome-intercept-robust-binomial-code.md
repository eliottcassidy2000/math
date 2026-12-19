# An explicit rounding margin for the palindromic chord code

The [palindrome carry identity](https://github.com/eliottcassidy2000/math/blob/5a03cac71aea68fd72e711a89a0b7493e4deec16/research/chord-disk-palindromic-intercept-binary-monotonicity.md) shows adjacent upper-half labels have different Hamilton counts. For its balanced code, it also gives an explicit pair-specific error margin without computing the full path polynomial. Padding with either of the fixed equal collars does not change the gap.

**Derive a closed carry sum.** Let s be an h-bit upper-half word, x its numeric value, and r the number of trailing ones before an increment, so the unchanged prefix length is ℓ=h−r−1. By the carry identity the positive drop in H on that increment is 3(2 floor(x/2^(r+1))−2^ℓ+1)−1+2b, with b the final prefix bit. Set y=x−2^(h−1). Since 2 floor(x/2^(r+1))−2^ℓ=2 floor(y/2^(r+1)), the drop is
```
6 floor(y/2^(r+1)) + 2 + 2b.
```
Consider two successive balanced labels in the upper half. Their first change in the free bits is a pivot 0→1, and for some a≥1,b_0≥0 the two labels have the form
```
L 0 1^a 0^b_0   and   L 1 0^(b_0+1) 1^(a−1).
```
This is the usual next word of fixed weight: the smaller has maximal suffix of weight a; the larger takes the minimal suffix of weight a−1. Their integer difference is 2^b_0+2^(a−1)−1. For any intervening elementary increment except the one crossing this pivot, it suffices below that the drop is ≥2.

**A local lower bound.** Every elementary drop is at least two. A stronger bound follows by charging the pivot-crossing increment. At that increment, B=2·value(L)−(2^|L|−1); hence the single drop is ≥3B−1. If L has a second 1 at position j, then B≥1+2^(|L|−j+1). This can be combined with the integer-gap lower bound to price individual balanced fibers without enumerating their full counts.

In particular, the exact per-neighbor certificate
```
H(s rev(s))−H(s' rev(s')) ≥ 2(2^b_0+2^(a−1)−2)+3B−1
```
keeps both registers: the physical distance between candidate addresses and the unchanged-prefix imbalance. It transfers unchanged to H(A^h s rev(s) B^h) and to its equal alternating collars because those contributions are constant on the fiber. A measured count within half the smallest of these certified separations in a chosen address list decodes uniquely up to transpose. No claim of sharp uniform balanced minimum is made.
