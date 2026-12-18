# The high buffer of a Collatz 110 run starts above 9m/4

In the [110 reciprocal-budget argument](https://github.com/eliottcassidy2000/math/blob/6e810eacae2687cb22a9f8630183e685fc9b0bd3/research/heraclitus-collatz-110-return-runs-reciprocal-gap-budget.md), one marked block is r consecutive low dominoes followed by a buffer z. A low domino starts at x with 3x+1<4m, and its partner is y=(3x+1)/2<2m. If the buffer is high (z>=2m), then y→z uses exactly one halving; any larger exponent gives z<(6m+1)/4<2m. In particular z=(9x+5)/4>9m/4, where x is the last domino's start. The 9/4 here is the two-odd-step exit multiplier, while 9/8 is the two-odd-step internal return multiplier; the latter has one additional halving. The marked endpoint and integer carry distinguish both from a modular return.

The first domino costs at most 5/3 in the normalized reciprocal W=m/x, and each additional one costs at most 40/27<3/2, by the internal return factor 9/8. The high buffer costs at most 4/9, so its block costs at most 3(2r+1)/4−5/36. Low-buffer blocks retain the original 3(2r+1)/4 bound. Any remaining high site costs at most 1/2, which is below 3/4−5/36. The possible single low-boundary correction stays 1/1000 for m>=1000. In particular, there is no second charge for the same high buffer.

Thus Σ W <= 3k/4−5s/36+1/1000. This is the [real exit debit](https://github.com/eliottcassidy2000/math/blob/ddc6c40bd92f9f167c0f2f351eb25d2c80c09497/research/weil-collatz-suffix-width-with-exit-debit.md) applied on the image side, with the block charge fused before summation. The three retained marks are the integer-address carry, the residue/real-return distinction, and the archimedean ceiling opposed to the integral width floor. See the atlas cards [same-address descent](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/same-address-descent/archive-notes.md), [residue alias vs exact return](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/residue-alias-vs-exact-return/archive-notes.md), and [height envelope](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/height-volume-envelope/archive-notes.md).

Use the parent proof's JavaScript and [pinned CSV](https://github.com/anotb/collatz-density/blob/7c2ce7463fe6704c93c3d4f45f4f603062c4c1d4/cycles/lengths.csv). Replace the iterative update and the final expected quota by:

```js
const next=quota(27000n*k-5000n*floor+36n,36000n);
// Expected best[1]: 45114684020936n
```

The first row still minimizes over all 447 rows, now forcing at least **45,114,684,020,936 high odd sites** on the source's stated inputs, an increase of 1,035,534,803 over the listed 110 cutoff. Unlike the parent proof, this note does not replay the unlisted tail. It excludes no period independently of cycle shape.
