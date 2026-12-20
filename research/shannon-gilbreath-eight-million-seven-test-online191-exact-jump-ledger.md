# Eight million online with the unchanged seven tests: depth191

Continue the [four-million depth161 proof](https://github.com/eliottcassidy2000/math/blob/6b28dfaa7950431208804d00b186f9de588e3690/research/shannon-gilbreath-seven-test-online-four-million-sharp161-ambiguous-endpoint.md) by [singleton tail restart](https://github.com/eliottcassidy2000/math/blob/b01b0e328ae7d4ebe17a0cca08786d3d455bfdce/research/shannon-gilbreath-online-tail-restart-linear-space-free-base.md). With Q={3,5,7,11,13,61,151} unchanged, every prefix through 8,388,608 gaps is certified with no exact magnitudes, direct endpoint or future bands. Maximum provisional and final binary reset is191, compared with actual sharp depth174. The [two-prime augmentation](https://github.com/eliottcassidy2000/math/blob/3e76993034176c6c9f210637d7d55b1d77a1b348/research/shannon-gilbreath-eight-million-sharp174-exact-two-prime-augmentation.md) establishes row174 at the final prefix; this proof concerns unaugmented online coverage.

The restart used last singleton layer 4194302 at position 71378569, with tail starting at 4194140. It recertified the two open layers of the previous 4m checkpoint. Exact first-increase events of the provisional depth (prefix, old, new):
```
4837802 161 165
4837803 165 166
5418131 166 168
5418137 168 170
5418143 170 171
5418145 171 174
5418153 174 186
5418161 186 187
5418163 187 191
```
There are no further increases through N. Earlier coarse inflation 161→166 is unrelated to the later physical bad pairs at the actual deadline174; the 174 certificate needs only the two rejecting-factor clauses. Peak open diagonal register 218, requests 1195822400, nonterminal ops 63526413, closures 3015129. Final endpoint 148948157 forced by the seven tests and bands.

```
4194304 161 161 161 3 3 805 0 0
4718592 161 161 161 2 66 131134661 31 377596
5242880 166 166 166 1 108 265464883 62 755109
5767168 191 191 191 1 108 414245243 94 1132142
6291456 191 191 191 1 108 570076413 128 1509361
6815744 191 191 191 1 108 726533872 161 1885929
7340032 191 191 191 1 108 882809881 195 2262531
7864320 191 191 191 2 108 1039407343 230 2638666
8388608 191 191 191 1 218 1195822400 264 3015129
```
Reproduce with the complete source in the [tail restart](https://github.com/eliottcassidy2000/math/blob/b01b0e328ae7d4ebe17a0cca08786d3d455bfdce/research/shannon-gilbreath-online-tail-restart-linear-space-free-base.md), final call:
```js
const z=onlineTail([3,5,7,11,13,61,151],8388608,4194304,161);
if(z.final!==191||z.provisional!==191||z.peak!==218||z.positions.join()!=="148948157")throw Error(JSON.stringify(z));
console.log(z);
```
This is an exact online finite theorem, not indefinite renewal.
