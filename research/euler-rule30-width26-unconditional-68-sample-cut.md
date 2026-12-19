# The 24/109 equality walk already fails at sample 68 from an unrestricted start

The [24/109 width-26 bound](https://github.com/eliottcassidy2000/math/blob/d2429c58ef1388a0fab5156b448392b8c4d8fb32/research/rule30-width26-time-upper-twenty-four-over-109.md) proves that its equality cycle cannot repeat indefinitely by testing a stable projection bank. The same failure is stronger: it occurs at sample 68 even **without** any periodic history. Start with all width-24 states, advance 24 samples, lift by all four choices of the two added coordinates, and enforce the rest at width 26. The last eight retained-bank counts are 888, 973, 1050, 1150, 1275, 1446, 1694, 0. This disproves the prefix itself for arbitrary width-26 initial states and free exterior.

Independent replay using the linked `hyb` routine:
```js
const cycle="11134141113411341113414111341113414";
const banned="11134141113411341113414";
const bank=hyb(cycle,26,24,68);
if(bank.length!==68||bank.slice(-8).join()!=="888,973,1050,1150,1275,1446,1694,0")throw Error("raw prefix");
const bits=w=>[...w].map(g=>"1"+"0".repeat(+g)).join("");
if(bits(cycle).slice(0,68)!==bits(banned).slice(0,68))throw Error("factor");
```
The complete forbidden factor has 23 gaps and lasts 72 samples. This can be intersected with the enlarged graph as an ordinary substring exclusion, rather than as a special exception just for the equality walk. No new optimal rate is claimed. This distinction is the same one that matters in the Gilbreath wall: eliminating a stationary register is weaker than excluding a raw block from every entrance state.

## Shorter cut by moving the entrance

The same failing sample can be reached with a shorter entrance. Rotate the 109-sample equality word by four whole gaps. The raw width-26 bank now fails after 58 samples (last four counts 1275, 1446, 1694, 0). The shorter forbidden factor is `4141113411341113414` (19 gaps, 62 samples). It subsumes the phase-zero cut. Rotations by one, two and three gaps first fail after 66, 64 and 62 samples respectively; rotations five and six did not fail in the first 120 samples. This does not assert shortest over all factors.

Replay: `hyb(cycle.slice(4)+cycle.slice(0,4),26,24,58)`.
