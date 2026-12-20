# One small prime restores the sharp million-gap deadline

Keep the alternative optimal nine-test panel (the one with 1237 rather than 761) and add **193**. The ten tests are **{3, 5, 13, 43, 47, 67, 193, 1223, 1237, 1409}**. On the first **1,048,576 odd-prime half-gaps**, their standard four-wide bands and parities plus the starting position 3 force a common, entirely binary **row 146**, and the earlier leading wall. No exact half-gap or endpoint after 3 is supplied. The real-prime fixture ends at 16,290,089.

The [single-midpoint obstruction](https://github.com/eliottcassidy2000/math/blob/d71b69c6db575eecaae61ded67fbe4b7a6d17cf7/research/littlewood-gilbreath-both-nine-panels-renew-once-fail-at-million.md) proves an extra test is needed when keeping this original nine-panel, and any added prime achieving this must be at least 193. The two factors 193 and 57,587 are the only ways that prime-divisibility tests can reject that witness. Therefore the *one-prime extension is sharp both in number of added tests and their smallest possible maximum*. This does not assert global minimality among panels that can drop old tests. The earlier deadline is impossible even on the actual tape, whose row 145 has a 2, as in the [full-wheel certificate](https://github.com/eliottcassidy2000/math/blob/64efacb9c7f22bca3877c377f3679b8b810578ad/research/weil-gilbreath-million-prefix-zero-reads-sharp-binary146.md).

## Replay of all linked paths

Use `fixture` and `addWheel` verbatim from [the original doubling algorithm](https://github.com/eliottcassidy2000/math/blob/72e13fafadbc56af496aebe139267324c7b8b843/research/shannon-gilbreath-same-nine-prime-wheel-doubles-prefix-binary-134.md), replacing its last two lines with:

```js
const q=[3,5,13,43,47,67,193,1223,1237,1409];
const r=addWheel(q,1048576,146);
if(r.full!==146 || r.blocks!==106047 || r.pairs!==29553001 ||
   r.prime!==16290089 || r.compactions!==10) throw Error(JSON.stringify(r));
console.log(r);
```

The 106,047 independent blocks start with 285,420 nonconstant raw sites. At rows 120, 130, 140 the nonconstant counts are respectively 68, 17, 6. At 146 every one is gone and the maximum terminal is 1. Intermediate row minima and maxima are not approximated: reduction and periodic diagram collection preserve exact functions on all compatible paths. Raw exact heights are used only for generating the observation fixture. This is a finite renewal result, not a proof that a fixed panel works forever.
