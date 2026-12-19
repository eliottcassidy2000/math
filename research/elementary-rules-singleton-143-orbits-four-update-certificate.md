# All 143 elementary singleton patterns are settled after four updates

[Wolfram reported 143 complete patterns](https://wolframscience.com/nks/notes-6-6--uniqueness-of-patterns-in-cellular-automata/) from the one-black-cell seed. Here is a finite certificate for the full infinite histories: the cumulative numbers of distinct histories through times 0,1,2,3,4 are **1,16,112,136,143**, and stay at 143. Four updates are necessary and sufficient for this census. Space coordinates and time origins are named. If just spatial reflection is identified, there are 89 classes: 35 reflection-fixed histories and 54 pairs. This is not the usual 88 truth-table orbits under reflection and color conjugacy: conjugacy also changes the initial seed.

**Certificate.** For each rule, let T be the 3-bit neighborhoods appearing in rows 0 through 3 (compute on the infinite uniform background). In 218 cases their one-step closure follows from checking 32 length-five words: if all three overlapping triples belong to T, the image triple must also belong. The remaining 38 split into nine explicit classes below. On their stated shapes the listed rules agree, and the shapes are preserved by inspection of their boundaries.
- Representatives 6 and 20 each describe a singleton alternating with an adjacent pair, drifting left or right. Each has four rules in its class.
- Representatives 14 and 84 each describe a singleton becoming an adjacent pair that translates one site per step thereafter, left or right. Each has four rules in its class.
- Rule 50 grows an alternating occupied interval with a live left and right endpoint; its eight-rule class agrees on that interval at every time.
- Rule 90 and its eight-rule class stay on one parity sublattice per tick, and agree there. They all implement Rule 90 on those configurations.
- Rules 206, 220, 222 each generate a contiguous live interval, growing left, right, or both respectively. Each has two rules in its class.

Thus no neighborhood first appears after row 3. Agreement on the mask T now means equality of the entire history, and disagreement on a visited triple produces a different history by row 4 (or earlier divergence). The eight neighborhoods all appear for Rule 30, but the last one first appears in row 3, so no other rule shadows its fourth updated row as well as the previous rows. Rule counts by last-discovered input row (0,1,2,3) are (64,130,48,14); class counts by sizes 1,2,4,8,16 are 118,13,4,4,4.

```js
const masks=[],hist=Array.from({length:5},()=>new Set),bad=[];
function reflect(r){
  let q=0;
  for(let i=0;i<8;i++) q|=(r>>i&1)<<((i&2)|((i&1)<<2)|((i&4)>>2));
  return q;
}
const exception=new Map([
 [6,[6,38,134,166]],[14,[14,46,142,174]],[20,[20,52,148,180]],[84,[84,116,212,244]],
 [50,[50,58,114,122,178,186,242,250]],[90,[18,26,82,90,146,154,210,218]],
 [206,[206,238]],[220,[220,252]],[222,[222,254]]]);
for(let r=0;r<256;r++){
 let a=Array.from({length:21},(_,i)=>+(i===10)),b=0,T=0,trace="";
 for(let t=0;t<=4;t++){
   trace+="/"+a.join("");hist[t].add(trace);
   const I=a.map((x,i)=>((a[i-1]??b)<<2)|(x<<1)|(a[i+1]??b));
   if(t<=3) for(const u of I)T|=1<<u;
   a=I.map(u=>r>>u&1);b=r>>(7*b)&1;
 }
 masks[r]=T;
 const f=u=>r>>u&1;
 let certified=true;
 for(let u=0;u<32;u++){
  const v=u>>2,w=u>>1&7,x=u&7;
  if(!(T>>v&1)||!(T>>w&1)||!(T>>x&1))continue;
  if(!(T>>((f(v)<<2)|(f(w)<<1)|f(x))&1))certified=false;
 }
 if(!certified)bad.push(r);
}
if(hist.map(s=>s.size).join()!=="1,16,112,136,143")throw Error("counts");
if(bad.join()!==[...exception.values()].flat().sort((a,b)=>a-b).join())throw Error("exceptions");
const K=r=>masks[r]+"/"+(masks[r]&r),C=new Map;
for(let r=0;r<256;r++) C.set(K(r),r);
if(C.size!==143||[...C.values()].filter(r=>K(r)===K(reflect(r))).length!==35)throw Error("reflection");
```

Archive connections: [the moving-edge period census](https://github.com/eliottcassidy2000/math/blob/ee2eded5d195daab2e6d3cf58510d7d7248fb4d8/research/hardy-elementary-rule-singleton-moving-edge-period-census.md) uses a different quotient; [the local Rule 30 period-lift census](https://github.com/eliottcassidy2000/math/blob/5117f657330bb8f76c37413408d0243e51e63a01/research/elementary-rules-two-site-period-lift-census.md) distinguishes free-strips from this seed; [the marked-tower parity test](https://github.com/eliottcassidy2000/math/blob/a35a5da74cbe263823350c083c5bfb6fd8c7dfb9/research/marked-tower-labelled-arity-parity-anti-period.md) separately illustrates that a changed read changes the natural orbit classes.
