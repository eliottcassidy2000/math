# One spatial read never sees the mirror; two adjacent reads need eleven ticks

[Hardy's snub-cube necklace](./hardy-snub-cube-parity-necklace-rule90-golay-clock.md) gives two disjoint mirror orbits under Rule 90 even after quotienting by rotations. Complement its parity word 10110110100101101110010 to get a 23-site even tape w. Let S shift an integer mask cyclically to the left by one and T=S+S⁻¹ over F₂. The unknown input is any rotation of any time translate of either w or its reflected word. Here a tick reads the state before applying the next update.

**A single fixed site can never resolve chirality.** Reflect in the axis fixing that site. Reflection interchanges the two allowed orbit families, commutes with T, and fixes every read at the site. So two opposite inputs give the same infinite receipt, regardless of which site is chosen.

**Two fixed adjacent sites recover chirality in exactly eleven consecutive ticks**, even though only one output bit (which orientation) is demanded. In fact eleven ticks recover the whole marked even tape. Read sites 0 and 1. At time t the two outer coefficients of each Rule-90 light cone are both one. Inductively, after tick t−1 the interval [−t+1,t] is known; the tick-t read at 0 solves for −t and the read at 1 solves for t+1. Modulo 23 there is no alias through t=10. At that time 22 consecutive sites are known; even parity gives the last.

For sharpness, take w in the displayed indexing and use its ordinary character-order reversal Rw (the choice of reflection axis changes only the rotation label). The tapes S^21 T^1894 w and S^12 T Rw have integer masks 3533670 and 3523430, both valid, and identical first ten ticks. A tick encodes bit 0 plus twice bit 1; pack successive digits from least significant. The common ten-tick integer is 291854. The following exact replay only uses the two exhibited states:
```js
const s="10110110100101101110010", mask=(1<<23)-1;
const b=s=>[...s].reduce((x,c,j)=>x|((c==="0")<<j),0);
const L=x=>((x<<1)|(x>>>22))&mask, R=x=>(x>>>1)|((x&1)<<22);
const T=x=>L(x)^R(x);
function it(f,x,k){while(k--)x=f(x);return x}
function receipt(x,n){let r=0;for(let j=0;j<n;j++,x=T(x))r|=(x&3)<<(2*j);return r}
const u=it(L,it(T,b(s),1894),21),v=it(L,T(b([...s].reverse().join(""))),12);
if(u!==3533670||v!==3523430||receipt(u,10)!==291854||receipt(v,10)!==291854
 ||receipt(u,11)===receipt(v,11))throw Error("collision");
```

As a separate exact census, there are 1,553 ambiguous ten-tick two-site receipts across the two 47,081-state orientation families. This does not give a bound for adaptive moving taps or for prime-gap heights. The observer is the same light-cone reconstruction move as the seminar's twisted 36-site seam observer, but reflection here obstructs any one-site fixed read rather than providing a known symmetry to halve the unknown dimension.

## Placement: every two distinct sites have the same sharp eleven-tick budget

This holds for all eleven circular spacings, not just adjacent probes. Extend scalars to a characteristic-two splitting field of z^23−1. The even tapes lack the constant component. The remaining shift eigenvalues occur in eleven reciprocal pairs z,z⁻¹, with distinct Rule-90 eigenvalues z+z⁻¹ across the pairs: equality means the same two roots of a quadratic. Eleven time samples at a site therefore separate those eigenvalues by the Vandermonde matrix. For sites 0,d, each spatial 2×2 block on a reciprocal pair has determinant z^d+z^(-d), nonzero for 1≤d≤22, since z has prime order 23. Thus all even words are recovered at eleven ticks at any distinct sites.

Ten samples still fail even for mirror-only recovery at every spacing. The table gives the number of common receipts across the two orientation families, using the same cyclic tape conventions above.

| spacing | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| common ten-tick receipts | 1553 | 1561 | 1559 | 1537 | 1553 | 1549 | 1567 | 1563 | 1543 | 1551 | 1559 |

For a direct reproduction, enumerate the 2,047 time translates by iterating T and all 23 rotations of each; at each tick pack bit 0 plus twice bit d. Intersect the two receipt sets for each d. Reflection exchanges d and 23−d, so this exhausts placements. The best ten-tick placement (distance four) still leaves 1,537 ambiguous receipts. Thus moving the second fixed probe does not reduce the minimum horizon. This matches the two-track seminar distinction between observability and times to recover: the 23-ring has no divisor spacing, but the collision bound here concerns specific finite orientation orbits.

## Exact noisy thresholds, still independent of spacing

At any two distinct fixed sites, one wrong site-tick bit requires **19 ticks**; one wrong bit plus one announced erasure requires **21**; two wrong bits require **23**. These budgets are sharp even when only the mirror bit is desired. This is not a whole-probe fault model.

By the eleven-tick Vandermonde reconstruction, the eleven initial bits of each of the two scalar traces are independently arbitrary as the even initial tape varies. Each scalar trace satisfies the same order-eleven recurrence, with lag-mask 1309: to obtain the new bit, XOR the indicated bits of the immediately preceding eleven. This identity can be checked on the 22 even basis vectors e_j+e_22. The full spatial receipt code is therefore the direct product of two copies of a single truncated recurrence code; no spacing parameter remains. Exhausting the 2047 nonzero scalar seeds gives minimum weights 2,3,3,4,4,5 at horizons 18,19,20,21,22,23 respectively. This proves the upper bounds from ordinary Hamming distance. For lower bounds on mirror-only recovery, the following explicit opposite-orientation tape pairs work for each spacing d=1,…,11:

    [[7569672,6521128],[1442143,5636469],[2359155,5904581],[2936199,2936239],[6445642,885140],[4435149,5909885],[677622,5567396],[6721533,8296397],[5645732,5669004],[8244511,8328823],[7860873,8123025]]

For each pair, the observer difference at site d is identically zero and the site-0 difference starts with the eleven-bit seed encoded by the integer 8. Its weights at lengths 18,20,22 are 2,3,4. Thus the short receipt is compatible with both orientations under the corresponding fault budgets. The cross-orbit membership is verifiable by the orbit enumeration above. For a short arithmetic replay of the recurrence distances, use:

```js
const pc=x=>x.toString(2).replace(/0/g,"").length;
const H=[];
for(let seed=1;seed<2048;seed++){
 let word=seed;
 for(let t=11;t<23;t++)word|=(pc((word>>>(t-11))&1309)&1)<<t;
 H.push(word);
}
const ds=Array.from({length:6},(_,i)=>Math.min(...H.map(w=>pc(w&((1<<(18+i))-1)))));
if(String(ds)!=="2,3,3,4,4,5")throw Error("distance");
```

## Every nonzero difference is a cross-mirror difference

This makes the lower bounds independent even of the choice of linear readout. On the even tape space use the two reciprocal eleven-dimensional constituents as coordinates in F_(2048)², aligned so shift acts by (z,z⁻¹) and Rule 90 acts by the same multiplier z+z⁻¹ on both. Its order is 2047 and both coordinates of the snub tape are nonzero, as in Hardy's clock proof. Thus the time orbit fills the nonzero points of a line over F_(2048). Rotations move that line through 23 distinct slopes, since the slope is multiplied by z^(-2). The opposite mirror has a disjoint set of 23 such lines by Hardy's disjoint-orbit proof.

For any nonzero difference v, pick one permitted line from each family, with neither line containing v. The two lines are distinct and span the plane. Write v uniquely as the sum of vectors from the two lines. Both summands are nonzero, so they are an actual opposite-mirror pair. Hence for **any fixed binary linear bank**, the minimum distance between the two mirror transcripts is exactly the bank's minimum distance on all distinct even tapes (including distance zero if the bank has a kernel). This upgrades the explicit noisy witnesses above to a uniform lower-bound mechanism.

### Gapped reads: counting reports instead of ticks

At two distinct fixed probes with freely selected times, the exact total report budgets for no fault, one announced erasure, one wrong bit, and one wrong plus one erased bit are respectively **22, 24, 30, 32**, for whole-state or mirror-only recovery. This does not claim a time horizon for those schedules. The first eleven consecutive values at each probe give independent initial coordinates for its scalar recurrence. Time shifting cycles through all nonzero linear forms on those eleven bits: the recurrence multiplier is primitive, so its action on any nonzero form has orbit 2047. Every fixed report bank is a product code on these two independent eleven-bit states; its minimum distance is the lesser component distance.

Per probe, the minimum lengths are 11 from dimension, 12 for distance two from the parity extension, and 15 for distance three from the binary Hamming sphere bound and the [15,11,3] Hamming code. Distance four needs 16: puncturing a shorter bank would give an impossible length-14 distance-three bank, and extending the Hamming code by parity attains length 16. All generator columns in these codes are selectable at actual ticks; the construction needs no repeated physical report. The cross-mirror difference theorem makes each of these lower bounds valid for the mirror bit alone.
