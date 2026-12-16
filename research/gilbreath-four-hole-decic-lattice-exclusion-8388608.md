# No four-hole degree-ten cancellation through width 2^23

Run the [same seven-coordinate lattice test](https://github.com/eliottcassidy2000/math/blob/e1f20f8a7dfac6e0906d8f8cbd8ae73b89ea999c/research/gilbreath-four-hole-decic-lattice-exclusion-4194304.md) at b=1048576, i.e. width 8388608. Again the geometric baseline lies in the even lattice and the gap fence includes all physically possible shapes. At the new width all 4,330,342 charts fail. Thus width 2^24 is the next possible degree-ten four-hole board. This is the frozen minimum-sign model only.

Replay the linked script with its final two lines replaced by:
```js
const r=leaves(1048576);
if(r.tested!==4330342||r.matches.length) throw Error(JSON.stringify(r));
```
