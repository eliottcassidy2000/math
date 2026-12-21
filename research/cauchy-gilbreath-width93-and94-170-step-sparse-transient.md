# A 170-step sparse transient at both widths 93 and 94

For width H and cap s, write the binary overlap equation as b_j=v_j+v_(j+1), j=0,...,H-2. There is at most one forward successor when H>2s. At cap 46, the following certificate improves the [110-step](./shannon-gilbreath-width94-nonclock-110-step-transient.md) and [124-step](./euler-gilbreath-width94-124-step-transient.md) lower bounds, and gives the same lower bound at the smaller width.

Starting at zero at width 94, take the following reverse boundary choices, x <- ((x XOR (x>>1)) AND ((1<<93)-1)) OR (bit<<93).
```
11001100110011000000000000110011001101110100000001000010000101011001001110000010010010100100100001100000011000000000000000000000000000000000000000000000000000000111111100
```
All 170 states are nonzero, distinct and have weight at most 46. The final integer state, packing the lower slot into bit zero, is 4990449060281409720665414379. Because a permitted forward successor is unique, its exact distance to zero is 170.

There are two contiguous width-93 projections. The lower 93 slots lose the first reverse state and have distance 169. The upper 93 slots lose **none**: the projected states are distinct and nonzero, and the projection commutes with the overlap. In particular a width-93 state also takes exactly 170 steps; its last-state weight is 39. This treats both paths as transients to zero, not as lifts of nonzero CRT cycles.

## A general projection bound at fixed cap

For H>=h>2s, every bi-infinite trajectory or finite trajectory heading to zero projects to a valid trajectory in every contiguous h-slot window. If a trajectory heads to zero, its exact zero hitting time is the **maximum** of the hitting times of its projected trajectories: all projections then stay zero, and the windows cover every coordinate. Therefore the maximum zero hitting time is nonincreasing in admissible width at the same fixed cap. More generally if the small graph has preperiod bounded by D on every infinite forward trajectory, the bigger graph also has preperiod at most D. After D each projected trajectory is periodic, and the least common multiple of the projection periods repeats the entire state. This does not find the maximal transient in the smaller graph; it says exactly where a finite upper bound would transfer.

## Exact certificate replay

```js
const p="11001100110011000000000000110011001101110100000001000010000101011001001110000010010010100100100001100000011000000000000000000000000000000000000000000000000000000111111100";
const top=1n<<93n, mask=top-1n;
let x=0n;
const full=new Set, lower=new Set, upper=new Set;
function w(x){let h=0;for(;x;x&=x-1n)h++;return h}
for(const b of p){
 x=((x^(x>>1n))&mask)|(b==="1"?top:0n);
 if(x===0n||full.has(x)||w(x)>46)throw Error("invalid step");
 full.add(x);
 lower.add(x&mask);
 if((x>>1n)===0n||upper.has(x>>1n))throw Error("invalid 93 projection");
 upper.add(x>>1n);
}
if(full.size!==170||upper.size!==170||!lower.has(0n)||
   lower.size!==170||x!==4990449060281409720665414379n)throw Error("bad witness");
```
A bounded reverse beam selected this word, but the certificate does not depend on the beam or on any probabilistic premise.

## Archive crosswalk

- [Shifted reserve ladder](./cauchy-gilbreath-shifted-short-tape-reserve-ladder.md): a marked shift changes which finite boundary must be protected. Here the choice of the upper versus lower window changes the certified duration by one.
- [Caged toothpick blocker law](../01-canon/theorems/THM-2388-thirteen-root-multiplicity-reflection-and-blocker-caged-toothpick-law.md): a local observable can certify persistence without describing the whole growth graph. The verified reverse word likewise certifies only one marked path.
- [Tournament joint parity](../05-knowledge/results/tournament_joint_parity_20261102/README.md): retain overlapping named observations rather than combining them as independent summaries. Covering all slots is enough for the exact maximum rule, without an independence assumption.

These are finite parity dynamics, not a realization on the prime tape or an integer-height bound.
