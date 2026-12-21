# Exact long-gap prices for the first two paired Fermat fences

[Euclid's paired fence](https://github.com/eliottcassidy2000/math/blob/17d39d6f6ba78f897b32921b4b8cd569aefdb2ef/research/euclid-gilbreath-paired-four-shorts-wheel-fence.md) reaches R=2w−3 when w+1 is prime and the first prime not dividing B is w+1. The primorial choice of B does not suffice in either of the first two cases. The exact first affordable B is **seven times the primorial** in both, with different small-prime obstructions.

|w|Least B|Least A at that B|Largest tested wheel|
|--:|--:|--:|--:|
|4|42|24|13|
|16|210210|84330|61|

For R=2w−3 the two possible paired positions given by the run cap are w−2 and w−1. As in the fence proof, both middle arcs must align mod q=w+1, forcing A≡2B mod q. At j=w−1 alignment leaves residue zero as the only hole of those arcs, but the initial offset occupies it. Thus only j=w−2 survives, with run lengths (w−3,w−1,w−1,w−1). For p|B, the offsets include 0,A,2A,3A,4A and no others mod p. This forces A to be a multiple of 6 in the w=4 case and 30 in the w=16 case; this is also sufficient at the primes dividing B. Primes above 4w−1 cannot be filled.

At w=4 the multipliers 1 and 2 have no eligible A, 3 and 6 first fail mod 11, 4 fails mod 7, and 5 is excluded by q=5. At w=16 the exact rejection census below lists the first offending prime in increasing order. Rows sum to the number of candidates.

| B multiplier | 19 | 23 | 29 | 31 | 37 |
|--:|--:|--:|--:|--:|--:|
|1|53|5|0|0|1|
|2|105|11|1|0|1|
|3|158|15|2|1|1|
|4|211|20|4|0|1|
|5|263|24|4|2|1|
|6|315|30|4|3|1|

Replay in plain Python:

```python
def prime(p):
    return p >= 2 and all(p % d for d in range(2, 1 + int(p**0.5)))

def failure(w, A, B):
    x, offsets = 0, [0]
    for r in (w-3, w-1, w-1, w-1):
        x += A
        offsets.append(x)
        for _ in range(r):
            x += B
            offsets.append(x)
    return next((p for p in range(2, 4*w)
                 if prime(p) and len({x%p for x in offsets}) == p), None)

for w, base, g, expected in ((4, 6, 6, (42,24)),
                            (16, 30030, 30, (210210,84330))):
    q = w+1
    hits = [(B,A) for B in range(base, 8*base, base) if B%q
                  for A in range(g, B, g) if (A-2*B)%q == 0
                  if failure(w, A, B) is None]
    assert min(hits) == expected
```

The coincidence of the multiplier 7 is not a universal law established here. The run-cap geometry forces the shape, while the wheel immediately above q supplies most of the exclusions at w=16. These are exact all-wheel gap prices for the synthetic shape, not consecutive-prime occurrences.
