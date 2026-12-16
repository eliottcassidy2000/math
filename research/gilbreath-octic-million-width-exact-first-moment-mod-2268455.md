# The full 2,268,455 modulus with exact first moment

For each of the (16,320) and (32,192) octic candidates at width 2^20, one distinct subset meets the eight slab counts and the first moment **exactly**, with moments 2–4 correct simultaneously modulo **2,268,455=5·7²·47·197**. This pins the first moment at the full modulus of the [previous pure modular construction](https://github.com/eliottcassidy2000/math/blob/d557039631b614fa20d6d44fc696ca3548adb6ad/research/gilbreath-octic-million-width-simultaneous-modulus-2268455.md). The [independent 2,191,189 repair](https://github.com/eliottcassidy2000/math/blob/232f619cff422503f11e313978830588503ab62b/research/gilbreath-octic-exact-first-moment-joint-modulus-2191189.md) uses a different modulus and need not give the same subsets.

The [opposite-swap repair](https://github.com/eliottcassidy2000/math/blob/1339b82ddf59c22c9cf427a8536d58c821ac50ac/research/gilbreath-octic-million-width-exact-first-moment-mod-2075395.md) initially reserved an entire slab for setting the exact sum. This is unnecessary: a clean 5,000-site central band in slab 3 (zero-based local offsets 5,500…10,499) suffices. The largest stage uses gap 11,515 inside slabs of length 16,384. Every such pair in slab 3 jumps **over** the clean band, so we regain every largest-stage pair in that slab without sacrificing the balance buffer. Smaller stages explicitly avoid using the band. The freely placed fixed-size subset in the band then absorbs the sum slack. Later opposite swaps preserve each slab quota and the exact sum.

For (16,320), the last-stage swap counts are (25,58,155). For (32,192), they are (16,169,56). Exact first moments are 3,302,993,564 and 3,102,832,264. The replay verifies all its moments again from the distinct subset indicator, not just the swap ledger. It does not realize the last three integer moments, which distinguishes this from the [exact width-2^21 solutions](https://github.com/eliottcassidy2000/math/blob/15a556869c3ce74709621c86a16e3112301bdd51/research/gilbreath-octic-two-shapes-width-2097152-rounded-prefix-sparse-repair.md).

```js
const go=undefined;
const data=[[16,320,["-20466","-1714020","-92772195","-3740958335","-119954980578"],[10484,1965,2047,2048,2048,6425,13812,6238]],[32,192,["-24610","-1372024","-47298298","-1206163514","-24401017387"],[10970,688,625,1024,1024,5489,15360,5743]]];
for(const row of data) console.log(go(row,[5,7,7,47,197]));
```
