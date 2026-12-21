# Which sites actually recover the width-52 Selfridge clock?

The [shortest ordinary Rule 90 clock](https://github.com/eliottcassidy2000/math/blob/aaad3f64ab2330e13bab0b3735df3435332bb0e4/research/weil-sierpinski-rule90-smallest-internal-selfridge-clocks.md) has width 52 and late period 252. A nonlinear lookup of the *whole* state recovers the marked exponent mod 36. Here choose a fixed subset of its distinct **spatial sites** and read one snapshot after the transient. The phase is unknown, and no second time or separate arithmetic input is supplied.

**Sharp result.** The full marked exponent needs **24 fixed spatial reads** with no fault, and **37** with one announced erasure. One wrong report makes exact recovery impossible even when every site is read. The same counts hold for the seven divisor marks as an observation of their *whole period* only if the task is to recover the phase (or the entire shifted future). They are not claimed for merely outputting the seven current bits, whose vectors can repeat at distinct phases. This is a different bank from [Fermat's named-deletion Pascal sidecar](https://github.com/eliottcassidy2000/math/blob/5c4dccf36eab2c68dd49eb96c2145a610e024525/research/fermat-selfridge-cover-pascal-exact-fault-read-budget.md) and [Heraclitus's arithmetic fiber](https://github.com/eliottcassidy2000/math/blob/a25606b23c1d24fce4aa170d1abd8b8f6606440e/research/heraclitus-selfridge-rule90-noisy-sidecar-sharp-mixed-budget.md).

## The four classes of spatial occupancies

Fix the impulse at 0. In eventual time class 0 mod 4 the active sites lie on the thirteen multiples of four. They are reflection-invariant and have overall parity zero, so the central site is zero and there are six mirrored bit pairs. On that subring the four-step evolution is ordinary width-13 Rule 90, whose nonzero late impulse cycle has length 63 (the eigenvalue at a primitive thirteenth root has order 63). The resulting 63 states are exactly the nonzero words of a six-dimensional subspace (V_0), the six mirrored bits. Time class 2 is (V_2=T^2V_0), supported on the thirteen sites congruent to 2 mod 4, again with six mirrored bits and the fixed site 26 zero. Each of their six-bit groups has an independent pair of physical copies.

In the odd time classes the states similarly run over the nonzero parts of (V_1=TV_0) and (V_3=TV_2). These spaces have zero intersection: (T) is invertible on the late unit part and (V_0,V_2) have disjoint carriers. Their sum has dimension twelve, and is exactly the even-parity code on the thirteen odd mirrored pairs. To see the parity relation, sum the odd outputs in one open semicircle from 0 to 26: each interior even input appears twice, and the only unmatched terms are the fixed sites 0 and 26, both zero. This argument concerns ordinary Rule 90, not a two-track or staggered update.

## Phase-sensitive differences

On each of the four nonzero orbits, identify the six-dimensional space with the additive field F₆₄ using the width-13 eigenvalue; advancing four steps multiplies by an element of order 63. The exponent mod nine records its coset under the unique multiplicative subgroup of order seven. **Every nonzero difference** v within this space occurs between two states in different phase cosets: choose u neither zero nor v with ((u+v)/u) outside that subgroup, which is possible since the ratio ranges over all nonzero field elements except one. Across odd classes 1 and 3, every difference with both components nonzero in (V_1\oplus V_3) already changes the mod-four phase. Therefore the phase-distinguishing odd differences are exactly all nonzero even words on the thirteen mirrored pairs. In particular every pair of odd mirrored positions is the entire logical difference of some two legal phases.

## Count fixed reads

For time classes 0 and 2, any single logical bit can be the only difference between phases. We must read at least one physical copy of each of the six plus six bits, or both copies for the erasure requirement. For odd time classes a zero-fault bank may omit at most one of the thirteen logical positions, since any two form a possible difference. In the one-erasure bank each pair must have multiplicities adding to at least two. The minimum is thirteen (one per logical bit; omitting one would instead force two of each other bit).

These quotas suffice across the even classes as well: the even carriers are disjoint, each true even state has a nonzero logical bit, and a late odd state has at least two nonzero logical bits. In the noiseless bank at most one odd bit is omitted, so odd is still detected; the erasure bank retains phase distance at least two. Thus the respective sums are 12+12 and 24+13. Minimum physical phase distance is two even with all sites, attained by an even-class one-bit difference and its reflection, so one wrong reply is uncorrectable. This limiting distance comes from a *labeled physical mirror pair*, not from the unmarked Sierpiński shape.

A 252-state integer replay:
```js
const N=52n, M=(1n<<N)-1n;
const rot=(a,k)=>((a<<k)|(a>>(N-k)))&M, T=a=>rot(a,1n)^rot(a,51n);
let x=1n,W=[];for(let t=0;t<254;t++){if(t>=2)W.push(x);x=T(x)}
if(x!==W[0]||new Set(W).size!==252)throw Error("orbit");
const odd=Array.from({length:13},(_,j)=>2*j+1);
const pat=x=>odd.reduce((s,i,j)=>s|Number((x>>BigInt(i))&1n)<<j,0);
const u=W.map((x,i)=>[pat(x),(i+2)%36]).filter(([,t])=>t&1);
const d=new Set;for(const [x,p] of u)for(const [y,q] of u)if(p!==q)d.add(x^y);
if(d.size!==4095||d.has(0))throw Error("odd phase distances");
```
Neither this snapshot theorem nor the previous width result bounds the number of primes needed in a different cover, and neither determines the smallest Sierpiński multiplier.
