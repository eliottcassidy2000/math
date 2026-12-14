# Cap-14 mode 2: exact Rule 90 reconstruction and the 57-label start exclusion

This is for ordered strips with full gaps at most 14 and `abs(g[i+1]-g[i]) == 2 (mod 3)`, not for general Gilbreath cones. Use the 89-wheel admissible relative shapes (the partial-residue masks at each prime must be proper), and handle actual prime starts at most 241 by the separate exact scan in the established replay. Following [Euler's 58-label step](https://github.com/eliottcassidy2000/abstract-structures/blob/ac4097db7a46d64cb0c6ab2a5a6459e67c7e96be/cards/marked-ray-escape/gilbreath-cap14-fifty-eight-address-exclusion.md), the next arithmetic rung is: **no 57-label actual consecutive-prime strip in this cap and mode starts at or below 10^21**. Longer strips are excluded by their 57-label prefixes.

## The binary object and its smallest supplementary alphabet

The top bit at position i is g[i]/2 mod 2. Every absolute-difference step reduces to XOR of neighboring bits; with the half-gap row indexed by its left endpoint this is the staggered Rule 90 stencil. Thus any alias at the top is invisible to the entire binary triangle. Absolute prime starts are not part of this relative-shape code.

| Labels | Admissible shapes | Different binary tops | Pairs with same binary top | Largest fiber | Minimum length of a contiguous block within one binary row |
|---:|---:|---:|---:|---:|---:|
|56|422|414|10|3|Impossible without a mark|
|57|200|198|2|2|Impossible without a mark|
|58|72|72|0|1|12 (depth 44, offset 0)|
|59|18|18|0|1|7 (depth 45, offset 1)|
|60|2|2|0|1|1 (depth 57, offset 0)|

At 57 labels both aliases differ in only one full gap, with alternatives 8 and 12. One alias changes the first gap, the other the last. Hence no single fixed raw gap read suffices, but one adaptive gap read does: query the endpoint specified by the binary top. There is also one fixed *bit of a function of both endpoints*: XOR the mod-two residues of floor(g[first]/4) and floor(g[last]/4). Each aliased pair flips exactly one operand. This bit is optimal among arbitrary supplementary alphabets, since there is a two-element fiber. At 56 labels, each aliased pair differs in exactly one of its two endpoint gaps. Reading the sum of the full endpoint gaps modulo 3 resolves every pair, as checked in the replay. That ternary alphabet is optimal, since the largest fiber has size three. This supplies only a terminal mark, not all the second-bit gap data.

The [exact replay](https://github.com/eliottcassidy2000/math/blob/a247cf77f77619c61f1ddee1367793f177e235f3/research/replay_gilbreath_cap14_rule90_endpoint_marks_20261214.js) builds all shapes by appending even gaps in increasing order. It only prunes a prefix when the difference test fails or some occupied prime mask is full; neither failure can be repaired by extension. The complete binary rows are obtained by finite adjacent XOR. The block-minimality checks all positions, lengths and depths; after an entire row collides it can stop because every further row factors through it. The checksum lower bounds are just the fiber-size bound.

## Exact address count for the 57-label family

Over all 200 ordered shapes, for starts above 241 and through 10^21, cumulative surviving shape/address pairs:
```
last prime      79      83     101   127  163  211  227
pairs       415340  175950   17420   791   29    3    0
```
Reuse the [pinned CRT replay](https://github.com/eliottcassidy2000/math/blob/051e4a95fae7d0dd98fb2be6d5ad020368b3d309/research/replay_gilbreath_cap14_absolute_starts_20261214.js). Add `57:[]` to the `out` object. Keep the small-start scan. Replace its final block beginning `const S=shapes()` by:
```js
const S=shapes()[57], Z=S.map(A=>audit(A,10n**21n));
const ans=[79,83,101,127,163,211,227].map(p=>Z.reduce((s,z)=>s+z.count[p],0));
if(S.length!==200 || ans.join()!=='415340,175950,17420,791,29,3,0')
 throw Error('57-address census');
console.log(ans);
```
This result uses only a necessary wheel test after shape enumeration: no assertion that surviving addresses realize prime strips, and no cap-independent wall conclusion.
