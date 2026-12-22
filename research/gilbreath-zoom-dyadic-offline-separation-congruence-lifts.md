# Offline zoom improvements on infinite dyadic exponent classes

Let F(B) be the least raw cap that lifts every finite coarse word over {0,...,B} in the [doubled absolute-difference model](https://github.com/eliottcassidy2000/math/blob/34d812f1d720b093db24d15a6b3bc3420d94bb5d/research/euclid-gilbreath-nonbinary-zoom-sharp-raw-cap.md). The function is nondecreasing in B simply by alphabet inclusion. Apply this to [Shannon's all-length larger-forbidden-band certificates](https://github.com/eliottcassidy2000/math/blob/a6a89b31a89e547628323182abd8bde3dd3410e3/research/shannon-gilbreath-offline-zoom-larger-forbidden-bands.md) at the larger alphabet B+1 rather than at the dyadic alphabet itself. For B=2^k:
```text
k ≡ 5 mod 10:   33 | B+1, hence F(B) ≤ 2(B+1)−5 = 2B−3.
k ≡ 33 mod 66:  67 | B+1, hence F(B) ≤ 2(B+1)−6 = 2B−4.
k ≡ 10 mod 20:  25 | B+1, hence F(B) ≤ 2(B+1)−4 = 2B−2.
k ≡ 34 mod 66:  67 | B+2, hence F(B) ≤ 2(B+2)−6 = 2B−2.
```
The congruences follow by repeated doubling: 2^5=−1 mod 33, 2^33=−1 mod 67, and 2^10=−1 mod 25; squaring gives the respective period divisibilities. No uniform assertion about other exponent classes is needed.

For example F(32)≤61, while one-symbol lookahead on the smaller dyadic alphabet B=32 already loses at cap 62 by the full-pair safety-game audit. The offline word may borrow the distance-33 carrier from a larger alphabet without ever asking a symbol 33. Thus this is a direct strict offline/online gap at that rung. This argument gives no all-rung online extinction theorem or prime realization; the [B=128 one-lookahead exclusion](https://github.com/eliottcassidy2000/math/blob/6f1db7bf11315cace31b3944c77e6cc5fc1cb2ac/research/gilbreath-zoom-one-lookahead-dyadic-128-extinction.md) is a separate finite engine.
