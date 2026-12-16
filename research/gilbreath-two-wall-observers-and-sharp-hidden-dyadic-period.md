# A Gilbreath wall can hide its whole dyadic clock in one anchor

This sharpens the [eventually constant cap-six clocks](https://github.com/eliottcassidy2000/math/blob/82c6d37f6fb73d3a4807ae38507f9f0779015166/research/gilbreath-eventually-constant-positive-tail-cap-six-exact-periods.md) and uses the [exact odd interval register](https://github.com/eliottcassidy2000/math/blob/4e968f8b2ec9911b959c377612d16c2510bd3358/research/gilbreath-cap-sixteen-ordered-reset-obstruction-and-arbitrary-delay.md). As in the [one-coordinate Pell observer](https://github.com/eliottcassidy2000/math/blob/0a009edbc4551490c909273afb5fb9a2bd709694/research/collatz-pell-dyadic-one-coordinate-observer-periods.md), a small observed period does not in itself bound the period of the marked state. The carriers are different; there is no claimed orbit identification.

## Two surviving histories read the exact joint period

Let an odd wall be driven by the even physical companion cells of an eventually constant bounded tape. Start with a full interval of possible odd anchors. After the driver settles to period P (a power of two by right-to-left nonexpansive induction), sample the wall across each P-step block. Write F for its block map. The intervals I,F(I),F²(I),… starting from the full allowed odd interval are nested intervals. At the first equality they stabilize, after at most |I|−1 strict inclusions. The same argument applies to any reachable interval I satisfying F(I)⊂I; when interested only in a different starting set, wait until its image enters the stable interval. Once the global interval is stable, every individual fold in a P-block preserves cardinality of that interval transported to its phase. A fold through the interior of a nonsingleton odd interval would strictly shrink it. Thus every fold on its physical domain is exactly a translation or a reflection. Any subset of survivors from earlier marks inherits this affine property. In the singleton case the survivor period just divides P.

From a fixed sufficiently late reference phase, each survivor u has a wall stream

    x_t(u) = b_t + ε_t u,   ε_t ∈ {+1,−1}.

Take T to be the least common period of the labeled collection of surviving wall histories. T divides 2P, and is dyadic. To see this, on the global stable reference interval F is an isometry onto itself, hence identity or reflection; after 2P each entry returns. If two *distinct* survivors both have a proper period, both their periods divide T/2. Two distinct readings determine the affine map, so x_(t+T/2)(u)=x_t(u) for all survivors. This contradicts minimality of T. Therefore **at most one distinct surviving anchor can have a shorter period than T**, and **any two distinct late histories determine T**. Two original anchors that have already merged do not count as two probes.

The exception can be checked from a single distinguishing phase. If the two affine maps at t and t+T/2 have the same slope but unequal intercept, there is no exception. With opposite slopes, equate them to get the only possible exceptional u, then verify it at the remaining phases. This is an arithmetic phase test, not an inference from the number of times a wall visits 1.

## Sharp: one history is constant and misses arbitrarily many bits

At cap eight take the physical positive tape 2 repeated J times, then 8 forever, with J≥1. In the first difference row its even interior has exactly one height-six mark at position J, all others zero. Among the possible original odd anchors, 5 puts the wall at 3 in that difference row, and both 1 and 5 occur as *distinct current wall states* there (e.g. original anchors 1 and 7). The only subsequent drivers are 0 and 6. The value 3 is fixed by both, and 1 and 5 exchange under 6. Pascal parity gives the driver bit binom(t−1,J−1) modulo 2, so the accumulated exchange bit is binom(t,J) modulo 2 by the hockey-stick identity. Its least eventual period is exactly the first power of two strictly greater than J: Lucas gives that power as a period, and its half fails by comparing t=J−2^floor(log₂ J) with t=J. Hence the anchor at 3 hides an arbitrarily large dyadic clock even if watched forever. The other two histories remain distinct and attain the full period. It is not a reset example.

Cap eight is the smallest cap where this loss can occur on a positive eventually constant even tape: at caps at most five the eventual wall is constant. Caps six and seven have the same positive even alphabet {2,4,6}, and after the first row in either cap the wall is ≤5. The cited cap-six dichotomy then either synchronizes all anchors at 1, or leaves only the binary 1/3 clock (both surviving anchors have the same least period). For a nonconstant exceptional example, cap twelve with top tape (4,12,2,2,…) has companion cycle 8,2. The stable block map is x→6−x on {1,3,5}. The center 3 has period 2 and either extreme has period 4.

These are eventually constant physical tapes. Neither the proof nor the replay assumes the prime gaps are eventually constant or proves the leading wall at 2 stays at 1.

## Replay

```js
const ck=x=>{if(!x)throw Error("observer replay failed")};
function period(a,s){
 const b=a.slice(1).map((x,i)=>Math.abs(x-a[i]));
 let v=[Math.abs(s-a[0]),...b];const st=[],seen=new Map();
 while(!seen.has(v.join())){seen.set(v.join(),st.length);st.push(v[0]);v=v.map((x,i)=>Math.abs(x-(v[i+1]??0)));}
 const start=seen.get(v.join()),tail=st.slice(start);let L=1;while(tail.some((x,i)=>x!==tail[(i+L)%tail.length]))L++;
 return [L,tail.slice(0,L)];
}
for(const J of [1,2,3,4,5,8,13,16,31,32]){
 const a=[...Array(J).fill(2),8];const L=2**(1+Math.floor(Math.log2(J)));
 ck(period(a,5)[0]===1&&period(a,5)[1][0]===3);
 for(const s of [1,3,7])ck(period(a,s)[0]===L);
}
const a=[4,12,2];
const p=[1,3,5,7,9,11].map(s=>period(a,s)[0]);
ck(p.join()==="2,4,4,2,4,4");
console.log("constant-anchor and half-period witnesses pass");
```
