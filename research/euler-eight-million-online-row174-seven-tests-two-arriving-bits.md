# The two targeted bits certify the whole online eight-million stream

The [two-bit final-prefix certificate](https://github.com/eliottcassidy2000/math/blob/1f3ef71e153647e20ebe9a01cb79a8b83ffb5f88/research/euler-eight-million-two-interval-bits-sharp-row174.md) also works **online**, with no future bands, added prime tests, exact magnitudes, or supplied endpoint. Start with the [certified four-million prefix](https://github.com/eliottcassidy2000/math/blob/6b28dfaa7950431208804d00b186f9de588e3690/research/shannon-gilbreath-seven-test-online-four-million-sharp161-ambiguous-endpoint.md), and continue with the same seven tests Q={3,5,7,11,13,61,151}. Acquire each named bit only when its right cut arrives:
- At layer 5417988: subtotal on [5415500,5417988) is 0 modulo 3.
- At layer 6957867: subtotal on [6956000,6957867) is 2 modulo 3.

Each left cut is already determined by the bands and Q. Comparing the subtotal modulo 3 at the two possible right positions forces respectively 93685643 and 122164667; neither exact position is input data. The online data structure keeps all open paths, including ones that will later die. After the corresponding bit arrives, restrict that layer only. Every prefix from the certified base to 8,388,608 gaps stays binary at depth 174. At the final prefix, the sharp actual depth is 174, and no fewer than two added interval bits can meet that deadline with Q intact, as proved by the two same-sign swaps in the prior final-prefix note.

Replay using the [online compaction source](https://github.com/eliottcassidy2000/math/blob/1d059a1a127a27fa45a484ba8513e5590fa12560/research/shannon-gilbreath-online-live-variable-compaction.md) and the [small-wheel predicate](https://github.com/eliottcassidy2000/math/blob/6bf02b556da71db17bee3b4231125a589dee1402/research/shannon-gilbreath-eight-million-online-sharp174-nine-tests-live-eight-variables.md) for speed. Define the following when the bands are read:
```js
const marks=new Map([[5417988,93685643],[6957867,122164667]]);
```
In the **online diagonal extension** only, replace its successor filter:
```js
if(!allowed(p)||(marks.has(j+1)&&marks.get(j+1)!==p))continue;
```
Do not change the base singleton replay, or apply the restriction at another layer even if the same position is a candidate. Then invoke:
```js
const z=onlineTail([3,5,7,11,13,61,151],8388608,4194304,174);
if(z.final!==174||z.provisional!==174||z.peak!==218||z.largestLive!==10||
 z.steps!==1137274092||z.positions.join()!=="148948157")throw Error(JSON.stringify(z));
```
The register never reached a provisional reset above 174, peak open states were 218, and the compaction samples saw at most ten live closed variables. Checkpoints at every 524,288 arrivals after the base all reported 174. This is stronger in acquisition economy than replacing the bits with 809 and 5897, but neither experiment establishes indefinite prime renewal.
