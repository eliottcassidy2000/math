# Frozen numerical covectors, reroutable phases

The [no shared native read result](https://github.com/eliottcassidy2000/math/commit/1b119b3652f9212a5420ce69926a78412173090f) fixes both the phase address and numerical covector. Reverse that scheduling choice: pre-purchase numerical directions, learn the separation, then route each direction to a phase where it is a native membership consequence. This is not [fixed storage with within-port recombination](https://github.com/eliottcassidy2000/absolute-shtuka/commit/b95172c696925e3b9bd4e0d77c3901634bc5e9ba), nor does it let a fixed read determine the separation. It describes reroutable measurement slots, with repeats allowed.

There are only three directions (up to nonzero scale) common to any two branches after routing is allowed:

| Native direction | First branch and absolute phase | Second branch and absolute phase |
|---|---|---|
| 10000 | t=1, phase 4, transverse | t=4, phase 2, transverse |
| 12220 | t=2, phase 0, transverse | t=3, phase 1, common normal |
| 12113 | t=2, phase 3, common normal | t=3, phase 4, transverse |

Every other direction occurs at one phase in one branch. This follows by listing six normalized directions of each of the 20 planes in the native basis table. Transversality is determined by pulling the vector back and comparing it with the known common normal in the [actual second-digit replay](https://github.com/eliottcassidy2000/math/commit/e38af62fa406aad9058ae5372a1a3470f9af720e). It is unchanged for all five initial chart origins. A direction which is the common normal in one branch offers no help there against honest competitors on that common affine hyperplane. Thus only the first row can share a useful slot.

## Exact price at distance D

Write N(D)=2D+(D mod 2), the known-branch optimum. The real projected alias {3,4} has no shared direction at all and costs 2N(D). The other real alias {1,4} costs
```
2 N(D) − ceil(D/2).
```
This is five clean reads instead of six, and twelve instead of fourteen at distance three. Reserving all four costs 4N(D)−ceil(D/2). The latter follows because {2,3} contributes 2N(D) without useful sharing, even though it has two mixed transverse/common directions. No other branch-pair intersections exist.

To prove the formula, let s copies of 10000 be reserved, with that phase noncentral in both branches. In either branch let y be the number of reads at its opposite phase, B the total on the other opposite pair, and c the central load. Compatible triples give s+y≥D and B≥D. The compatibility of any pair of phases also gives
```
c + min(s,y) + floor(B/2) ≥ D.
```
Take the opponent pair as balanced as possible to attain this constraint. These conditions suffice with one transverse covector per phase taken in a common complement to the common normal, containing the chosen shared direction in the corresponding branch. Restricting to the complement makes exactly the two known triples compatible. The least number of nonshared reads given s is attained by B=D and y=max(0,D−s): increasing B or y costs at least as much as it can save in c. Hence it is
```
f(s)=D + max(0,D−s) + max(0,ceil(D/2)−min(s,max(0,D−s))).
```
The total paid cost is s+2f(s), minimized at s=ceil(D/2) (including D=1). This also proves the lower bound allowing arbitrary types within each phase: its constraints came from genuine compatible full-plane intersections.

## Reproduction

Take the literal ordered basis table in the [native rank note](https://github.com/eliottcassidy2000/math/commit/1b119b3652f9212a5420ce69926a78412173090f). For each basis (u,v), take v and u+kv for k=0…4, then rescale first nonzero digit to 1. In the actual hinge replay, insert the following before its X sample. It checks the exact three crossings and their visibility at all origins:
```js
const wants=[
 [1,4,"10000",false],[2,0,"12220",false],[2,3,"12113",true],
 [3,1,"12220",true],[3,4,"12113",false],[4,2,"10000",false]
];
const marked = new Set(wants.map(x=>x[2]));
for(const {d,t,pairs,phases} of Table){
 const tag=phases.flatMap((R,j)=>R.filter(r=>marked.has(r[6].join("")))
   .map(r=>[t,(d+j)%5,r[6].join(""),eq(r.slice(0,5),pairs[0][2])]));
 if(JSON.stringify(tag.sort())!==JSON.stringify(wants.filter(x=>x[0]===t).sort()))throw Error("transversality");
}
const byDirection=new Map();
for(const {d,t,phases} of Table)if(d===0)for(let a=0;a<5;a++)for(const r of phases[a]){
 if(r[6].find(Boolean)!==1)continue;
 const k=r[6].join("");if(!byDirection.has(k))byDirection.set(k,[]);
 byDirection.get(k).push([t,a]);
}
const crossings=[...byDirection].filter(([,v])=>v.length>1).map(([k])=>k).sort();
if(crossings.join()!=="10000,12113,12220")throw Error(crossings);
```

The [projected-packet crosswalk](https://github.com/eliottcassidy2000/translations/blob/main/absolute-shtuka/frobenius-core-projected-packet-to-affine-lift-compatibility.md) is relevant: equality of printed directions only helps after one knows where to apply the read. This is a finite observer result; it does not identify what survives the terminal Witt elimination.
