# Actual nine-prime one-hole carrier: both outermost pulses now witnessed

Complete the [Cauchy six-of-eight census through one billion](https://github.com/eliottcassidy2000/math/blob/2a638ff34cec6a078f8ec33bbc4c266a1fc83bc4/research/cauchy-gilbreath-one-missing-cell-domino-wheel.md), using the [Gauss sparse defect law](https://github.com/eliottcassidy2000/math/blob/ee1919938729a78c6f69ef22569166036adf6eb7/research/gauss-gilbreath-two-column-graded-defect-source.md) and [Euclid's unit-seam stencil](https://github.com/eliottcassidy2000/math/blob/75dabd332df996e2f8d51d926617a67e14be6a65/research/euclid-gilbreath-unequal-two-shore-unit-seam-dipoles.md).

Segmented odd sieve from 999,999,001 until the first witness on both ends; scan eight half-gaps for the form (s,s±1,s∓1,...,s±1) or its reversal. Both missing literal patterns are found with unit scale and s=6.

```json
[
  {
    "side": "right",
    "q": [
      1653126499,
      1653126509,
      1653126523,
      1653126533,
      1653126547,
      1653126557,
      1653126571,
      1653126581,
      1653126593
    ],
    "g": [
      5,
      7,
      5,
      7,
      5,
      7,
      5,
      6
    ],
    "second": [
      2,
      2,
      2,
      2,
      2,
      2,
      1
    ],
    "third": [
      0,
      0,
      0,
      0,
      0,
      1
    ],
    "phase": 199
  },
  {
    "side": "left",
    "q": [
      2271010117,
      2271010129,
      2271010139,
      2271010153,
      2271010163,
      2271010177,
      2271010187,
      2271010201,
      2271010211
    ],
    "g": [
      6,
      5,
      7,
      5,
      7,
      5,
      7,
      5
    ],
    "second": [
      1,
      2,
      2,
      2,
      2,
      2,
      2
    ],
    "third": [
      1,
      0,
      0,
      0,
      0,
      0
    ],
    "phase": 187
  }
]
```

Every integer position in each closed window was independently trial-divided through its square root; the lists are exactly all primes in their intervals. The left repeat emits 100000, the right 000001. Combined with Cauchy's six distinct outputs, **all eight nine-site unit-defect literal rows occur on actual consecutive primes**, below 2,271,010,212. This is the full width-nine carrier language, not a universal statement about all prime tapes or the leading wall. The combined team census is a coverage result, not a claim of minimum witness for each shape.

The first-difference tape is the listed half-gap tuple; the second and third tuples in the JSON are its successive absolute differences. For explicit reconstruction, take j=1,u=0,e=-1 on the left and j=7,u=1,e=-1 on the right using Cauchy's notation. Both have s=6, complementary slope 5. The single repeated binary shore bond is at the extreme edge, so the normally paired two pulses are clipped to one.

Related archive directions: [Bott-periodic backbone](https://github.com/eliottcassidy2000/math/blob/5c7e086411ca395e317cae355ae95fe07c4c63cc/04-computation/bott_periodic_backbone_s199.py) distinguishes a parity clock from a further boundary state; [three-shadow target rank](https://github.com/eliottcassidy2000/math/blob/e1b5d24a26db9e42bbb85230e5f5f00388f518c1/research/shannon-gilbreath-three-shadow-target-rank-all-depths.md) retains named endpoint constraints; [Petersen port read budget](https://github.com/eliottcassidy2000/math) motivates marking the exact port rather than just a total. The finite witnesses preserve the end rather than treating it as an invisible interior translation.
