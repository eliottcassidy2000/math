# Every cross-sheet name swap breaks period-37 location decoding

This takes the vertex-name test in [Ramanujan's seminar cue](https://app.slack.com/archives/C0CR5PHT4LR/p1797527713218349) and separates it from wrong quadrilateral signs. Use [Heraclitus's perfect sheet calibrations](https://github.com/eliottcassidy2000/math/blob/f8b687fee1c2a6eb9227db07d3303b773c71391e/research/heraclitus-period37-quadrilateral-sheet-gauge-location.md). A name transposition means that a trusted list of sheet bits is applied with two entries interchanged, while the physical color/sign reads and the quadrilateral vertex labels themselves are unchanged. This is not a consistent renaming of the entire system, which could not destroy injectivity.

**Exact finite result.** A same-sheet transposition leaves the gauge unchanged. Every transposition across the two sheet classes makes a previously perfect gauge noninjective. This holds both for the two unordered calibrations and for all eight cyclic calibrations, with no exceptional cross-sheet pair. The unordered gauges lose 38–90 pairs each depending on the transposition. In mask 70844, swapping names 1 and 3 gives 90 collisions, including the two cycles (1,2,11,5) and (5,11,6,18); the two candidates are signed as in the color rule and are listed by the replay below. All counts refer to two-element former color fibers, not numbers of independent sign bits.

Gauge | cyclic or bag | nontrivial swaps | collision range | minimum trusted vertex reads for rejection
---|---|---:|---:|---:
70844 | bag | 80 | 38–90 | 8
105457 | bag | 77 | 38–90 | 7
29726 | cyclic | 80 | 22–69 | 8
56307 | cyclic | 72 | 22–69 | 6
70333 | cyclic | 81 | 22–69 | 9
70844 | cyclic | 80 | 26–64 | 8
70896 | cyclic | 77 | 22–69 | 7
105457 | cyclic | 77 | 26–64 | 7
105916 | cyclic | 77 | 22–69 | 7
113489 | cyclic | 80 | 22–69 | 8

**Exact audit reductions.** The graph of harmful swaps is the complete bipartite graph on the zero and one classes, of sizes a and b. Both are nonempty. An independently trusted read of a named vertex's actual calibration bit detects exactly the swaps incident to it. Thus a rejection bank must cover the edges, and the smaller side is optimal. If each named vertex has arbitrarily many independent audit copies and at most e reads are wrong and h are flagged erased, set d=2e+h+1. The tight fixed budget *just to reject a changed gauge* is d min(a,b): each cross pair needs combined multiplicity at least d, and a matching of size min(a,b) certifies the lower bound. This assumes a known reference for global sheet orientation; it audits the calibrated labels, not the color read itself.

*Identifying* the swap (or certifying no change) is different. In the noiseless case the optimum is 17 reads even adaptively. An upper bound is to query one side until a disagreement, after which at most the other side minus one sites remain to locate the second disagreement. For the lower bound, on the all-clean transcript the first side to become fully read must finish. Instead return a disagreement on its final site. Every not-yet-read site on the other side is then possible. If k sites on that side were read, at least b−k−1 more tests are needed (interchanging a,b if necessary), so the worst case is at least a+k+b−k−1=17. In the fixed noisy model, comparison of clean vs swap gives all cross pairs as possible supports of differences, while two swaps sharing an endpoint give all same-side pairs. Disjoint swaps give four sites and impose no stronger condition. The exact budget is consequently 18k if d=2k, and 18k+17 if d=2k+1. Indeed the two smallest multiplicities must sum to at least d; if one is below d/2, every other must be at least d minus the smallest. The constructions use balanced multiplicities, with one lower copy count in the odd case.

**Replay.** This builds native color pairs using the [negative digon construction](https://github.com/eliottcassidy2000/math/blob/b2c9d5aa08d2b32ddc49b43bf29a32684c2317f6/research/gilbreath-37-clock-antipodal-color-switches-and-three-42-prisms.md), creates the four color-wise affine comparisons of each two-candidate fiber, and tests every cross transposition. Run in Node.js. Only the within-gauge name fault is modeled: two different quadrilaterals collide *in the same corrupted gauge*. No prime-gap or shtuka conclusion is implied.

```js
const q=1<<18;
function m(a,b){let c=0;while(b){if(b&1)c^=a;b>>=1;a<<=1;if(a&q)a^=262273}return c}
function M([a,b],[c,d]){let t=m(b,d);return [m(a,c)^m(t,2048),m(a,d)^m(b,c)^t]}
function pw(u,n){let w=[1,0];while(n){if(n&1)w=M(w,u);n>>=1;u=M(u,u)}return w}
const z=[217303,134320], tt=Array.from({length:37},(_,i)=>pw(z,i)[1]), ix=new Map(Array.from({length:171},(_,i)=>[pw(pw([2,0],1533),i)[0],i]));
const colors=Array.from({length:18},()=>Array.from({length:18},()=>[]));
for(let i=1;i<=18;i++)for(let j=i+1;j<=18;j++){
 const inv=pw([m(tt[i],tt[j]),0],q-2)[0];
 colors[i-1][j-1]=colors[j-1][i-1]=[j-i,i+j].map(k=>ix.get(pw([m(tt[k],inv),0],511)[0]));
}
const maps=[new Map(),new Map()];
for(let a=0;a<18;a++)for(let b=a+1;b<18;b++)for(let c=b+1;c<18;c++)for(let d=c+1;d<18;d++){
 for(const v of [[a,b,c,d],[a,b,d,c],[a,c,b,d]])for(let s=0;s<16;s++){
 const w=[], rows={}, vs=v.reduce((t,i)=>t^1<<i,0);let parity=0;
 for(let k=0;k<4;k++){let i=v[k],j=v[(k+1)%4],bit=(s>>k)&1, label=colors[i][j][bit];
 w.push(label);rows[label]=[(1<<i)^(1<<j),bit];parity^=bit}
 let keys=[w.slice().sort((a,b)=>a-b).join(","),Array.from({length:8},(_,i)=>Array.from({length:4},(_,j)=>w[(8+i%4+(i<4?j:-j))%4]).join(",")).sort()[0]];
 for(let k=0;k<2;k++){const key=keys[k];if(!maps[k].has(key))maps[k].set(key,[]); maps[k].get(key).push({v,w,rows,parity,vs})}
 }
}
const coll=maps.map(D=>[...D.values()].filter(F=>F.length>1&&F[0].parity===F[1].parity).map(([a,b])=>({a,b,eq:Object.keys(a.rows).map(k=>[a.rows[k][0]^b.rows[k][0],a.rows[k][1]^b.rows[k][1]])})));
function pop(x){let r=0;while(x){x&=x-1;r++}return r}
const par=x=>pop(x)&1;
function hits(g,X){return X.filter(({eq})=>eq.every(([m,y])=>par(g&m)===y))}
const gs=[ [70844,105457], [29726,56307,70333,70844,70896,105457,105916,113489] ];
const expects=[[80,77],[80,72,81,80,77,77,77,80]];
const ranges=[[[38,90],[38,90]],[[22,69],[22,69],[22,69],[26,64],
              [22,69],[26,64],[22,69],[22,69]]];
const check=require("node:assert/strict");
check.deepEqual(coll.map(x=>x.length),[342,252]);
for(let k=0;k<2;k++)for(let h=0;h<gs[k].length;h++){
 const g=gs[k][h],counts=[];
 check.equal(hits(g,coll[k]).length,0);
 for(let i=0;i<18;i++)for(let j=i+1;j<18;j++)if(par(g&((1<<i)^(1<<j))))
     counts.push(hits(g^(1<<i)^(1<<j),coll[k]).length);
 check.equal(counts.length,expects[k][h]);
 check.deepEqual([Math.min(...counts),Math.max(...counts)],ranges[k][h]);
}
const sample=hits(70844^1^4,coll[0])[0];
console.log(sample.a,sample.b); // includes physical color-to-edge/sign dictionaries
```
