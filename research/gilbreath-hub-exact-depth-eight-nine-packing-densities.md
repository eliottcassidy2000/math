# Exact densities 3/8 and 5/14 for passing Gilbreath hub windows

On a single physical cap-291 hub tape, the maximum upper density of starts passing the individually permissive guard bank is **3/8 at depth eight** and **5/14 at depth nine**. Both are attained by periodic tapes. This sharpens the respective bounds 4/9 and 5/12 in [Riemann's tight-spacing result](https://github.com/eliottcassidy2000/math/blob/9e5ea9fe950aaf8fb4631700fb47a7c74bb7ebd1/research/riemann-gilbreath-tight-spacing-runs-and-density.md). Depth ten remains 1/6 by that result. The tests allow each window to pick its own prime phases. They do not give one global set of phases or a run of actual consecutive primes.

| Depth | Period in physical returns | Passing starts in a period | Word IDs in order |
|---|---:|---|---|
| 8 | 16 | 0, 2, 4, 8, 10, 13 | 38, 101, 37, 75, 61, 16, 92, 64, 56, 100, 56, 27, 92, 40, 87, 25 |
| 9 | 14 | 0, 2, 4, 7, 9 | 47, 102, 41, 66, 3, 65, 75, 38, 30, 41, 102, 15, 71, 3 |

## Upper bound by a short finite-state certificate

For consecutive passing starts take their positive gaps. Gap 1 is impossible at both depths. At depth eight exclude the nine substrings `22222, 2233, 3222, 2322, 2422, 234, 2323, 5222, 324`. At depth nine exclude `222, 42, 22322, 3223, 23233, 2332, 3322, 23232, 32322, 33323, 4322`. Here each digit is one gap. Every exclusion is checked on one finite physical tape using the shifted-box intersection for all of its starts. A phase chosen for one window does not constrain another window except through the shared digits.

Cap gaps at the window depth m for the finite-state read. This cannot create a forbidden word, since no excluded word uses the cap symbol, and it only decreases the sum of gaps. A state records the longest suffix that is a proper prefix of an excluded word. Drop an edge whenever appending its gap produces an excluded suffix. On this graph put weight v−ug on a gap g, with (u,v)=(3,8) or (5,14). The potential arrays in the replay satisfy
```
v − ug ≤ h(next) − h(current)
```
on every allowed edge (101 at depth eight, 155 at depth nine). Telescoping gives v·(number of gaps) ≤ u·(span) + max h, with max h=9 or 11. This is an interval bound on any tape, not just on periodic tapes. When the construction passes the direct residue check, its density attains the same bound.

This is a labeled overlap analogue of the [finite clock](https://github.com/eliottcassidy2000/abstract-structures/blob/5b9e2658d6d630e5a7e5946f8e772ec95e99883f/abstract-concepts/named-lock-masks-laminar-crt-periodic-hubs.md): keep the order of gaps and the named shared physical coordinates. An unweighted pair-spacing graph loses precisely the exclusions used here.

## Replay

Generate `blocks` and the 108 word offset sets `O` through the definition of `O` in the [standalone word compiler](https://github.com/eliottcassidy2000/abstract-structures/blob/b31ed421b7d910dcf2a7f77e8bfc9926ba537ee2/abstract-concepts/gilbreath-periodic-hub-optimal-two-word-alphabet.md). Use `prepare,witness` from the [depth-bank replay](https://github.com/eliottcassidy2000/math/blob/df079f5700c78c530b6bdc8b402ffe43062f8965/research/weil-gilbreath-hub-depth-reentry-through-thirty.md), and `solve` from [Riemann](https://github.com/eliottcassidy2000/math/blob/9e5ea9fe950aaf8fb4631700fb47a7c74bb7ebd1/research/riemann-gilbreath-tight-spacing-runs-and-density.md). In each exclusion call the period equals the entire linear tape length, so that no position is wrapped. The witness tables are checked separately with the raw endpoint residues, 732 window/guard comparisons in total.

```js
const certs=[{"m":8,"u":3,"v":8,"F":["22222","2233","3222","2322","2422","234","2323","5222","324"],"h":[0,2,4,6,8,7,4,6,8,5,9,4,6,2,4,6],"words":[38,101,37,75,61,16,92,64,56,100,56,27,92,40,87,25],"starts":[0,2,4,8,10,13]},{"m":9,"u":5,"v":14,"F":["222","42","22322","3223","23233","2332","3322","23232","32322","33323","4322"],"h":[0,4,8,5,7,11,0,4,11,3,7,10,6,3,7,7,11,5,9,4,8],"words":[47,102,41,66,3,65,75,38,30,41,102,15,71,3],"starts":[0,2,4,7,9]}];
for(const {m,u,v,F,h,words:WW,starts:S} of certs){
 if(solve(m,[0,1],m+1))throw Error("adjacent");
 for(const w of F){
  const A=[...w].reduce((s,z)=>(s.push(s.at(-1)+Number(z)),s),[0]);
  if(solve(m,A,A.at(-1)+m))throw Error("factor "+w);
 }
 const states=[...new Set(["",...F.flatMap(w=>Array.from({length:w.length-1},(_,i)=>w.slice(0,i+1)))])];
 let count=0;
 if(states.length!==h.length||h[0]!==0)throw Error("state order");
 for(let i=0;i<states.length;i++)for(let g=2;g<=m;g++){
  const w=states[i]+g;
  if(F.some(f=>w.endsWith(f)))continue;
  let j=0;
  for(let k=1;k<states.length;k++)if(states[k].length>states[j].length&&w.endsWith(states[k]))j=k;
  if(v-u*g>h[j]-h[i])throw Error("potential");
  count++;
 }
 if(count!==(m===8?101:155)||Math.max(...h)!==(m===8?9:11))throw Error("count");
 const guards=prepare(blocks,m).banks.map(x=>x[0]), good=[];
 if(guards.length!==(m===8?23:26))throw Error("bank");
 for(let s=0;s<WW.length;s++){
  const a=new Set();
  for(let j=0;j<m;j++)for(const o of O[WW[(s+j)%WW.length]])a.add(o+60060*j);
  let ok=true;
  for(const p of guards)if(new Set([...a].map(o=>o%p)).size===p)ok=false;
  if(ok)good.push(s);
 }
 if(String(good)!==String(S)||good.length*v!==WW.length*u)throw Error("witness");
}
```
