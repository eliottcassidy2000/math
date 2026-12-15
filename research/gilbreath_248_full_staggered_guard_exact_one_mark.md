# One exact 0/4 mark is optimal for the entire fixed three-plateau guard

For the prime 191,913,031 immediately after the gap 248, take the depth-172 tape at ending offsets −80 through +180. Freeze actual heights other than 0 and 4. Each of its 116 entries at 0 or 4 may independently be either value, except for supplied exact marks. These are synthetic residue-preserving completions of an actual prime-derived tape.

Use the [fixed staggered guard](https://github.com/eliottcassidy2000/math/blob/da58da3083c887ec1db6e246787c15f4b3e8a617/research/gilbreath_two_sided_cap_guard_exact_plateau_budget_20261215.md), at relative depth 63 on offsets 0–65, depth 3 on 96–97, depth 4 on 104–108, depth zero otherwise, and include every descending cell where the graph steps down. The [prior comparison](https://github.com/eliottcassidy2000/each-problem/blob/971a504dbd5ff7f9a1aab3cc209507b48bb026aa/gilbreath/248-gap-satellite-exact-one-mark-and-fifteen-mark-screen.md) found 15 exact marks in the independent-parent approximation, established one exact mark for the satellites, and gave an upper bound of 13 for the full guard.

**One exact mark is necessary and sufficient for the full guard:** fix the raw depth-172 height at +98 to its actual value 4. Then all 143 positive-depth guard cells and 187 zero-depth checks pass jointly. Without that mark, exactly two guard cells can fail: (ending offset +98, relative depth 1 or 2); both equal 6 when the marked height is 0. In particular these failures occur even if *every other* mark is fixed, so no different list of named 0/4 heights can substitute for +98 on this template. This is not a cost of certifying the entire supplied magnitude screen from the prime sequence.

## Exact common-input reduction

Use an ordered binary decision diagram for each height. Terminals are exact nonnegative heights, a switch node stores the two alternatives at one physical offset, and identical branch pairs are merged. To compute a difference, branch both parents simultaneously on their first common-order switch. If only one parent depends on it, reuse the other unchanged. At terminal pairs take the absolute difference. Induction gives exact evaluation for all switches; taking the maximum of the terminal values checks the cap without treating shared ancestors independently. With +98 fixed the fold uses only 479 distinct nonterminal switch nodes across the whole strip; with it free it uses 483. From relative depth 33 onward the entire surviving tape is fixed independent of **all** flips even if +98 is free. The remaining guard obstruction is therefore not a problem of cooling the deep plateau but of descending past that one early satellite.

## Replay
```js
const anchor=191913031, lo=anchor-7000, hi=anchor+8500;
const bad=new Uint8Array(hi-lo+1);
for(let j=2;j*j<=hi;j++)
  for(let v=Math.ceil(lo/j)*j;v<=hi;v+=j)bad[v-lo]=1;
const P=Array.from(bad).flatMap((q,i)=>q?[]:[lo+i]), k=P.indexOf(anchor);
if(k<252||P[k-1]!==191912783||k+180>=P.length)throw Error("sieve range");
let Y=P.slice(k-252,k+181);
for(let d=0;d<172;d++)Y=Y.slice(1).map((v,i)=>Math.abs(v-Y[i]));
if(Y.length!==261||Math.max(...Y)!==60||Y[178]!==4)throw Error("depth-172 tape");
const g=j=>j>=0&&j<=65?63:j>=96&&j<=97?3:j>=104&&j<=108?4:0;
const G=[];
for(let j=-79;j<=180;j++)for(let d=g(j);d<=Math.max(g(j),g(j-1));d++)G.push([j,d]);
if(G.length!==330||G.filter(x=>x[1]>0).length!==143||
   Y.filter(h=>h===0||h===4).length!==116)throw Error("guard coverage");

function verify(freeze){
  const V=Array(64).fill(Infinity), L=Array(64), H=Array(64);
  const M=Array.from({length:64},(_,i)=>i), nodes=new Map(), memo=new Map();
  function mk(v,l,h){
    if(l===h)return l;
    const key=[v,l,h].join(); if(nodes.has(key))return nodes.get(key);
    const u=V.length;V.push(v);L.push(l);H.push(h);M.push(Math.max(M[l],M[h]));
    nodes.set(key,u);return u;
  }
  function abs(a,b){
    if(a===b)return 0;
    if(a<64&&b<64)return Math.abs(a-b);
    if(a>b)[a,b]=[b,a];
    const key=[a,b].join();if(memo.has(key))return memo.get(key);
    const v=Math.min(V[a],V[b]);
    const u=mk(v,abs(V[a]===v?L[a]:a,V[b]===v?L[b]:b),
                 abs(V[a]===v?H[a]:a,V[b]===v?H[b]:b));
    memo.set(key,u);return u;
  }
  let row=Y.map((h,i)=>(h===0||h===4)&&!(freeze&&i===178)?mk(i,h,4-h):h);
  const failures=[];let sync=-1;
  for(let d=0;d<=63;d++){
    if(sync<0&&row.every(x=>x<64))sync=d;
    for(const [j,e] of G)if(e===d){
      const max=M[row[j+80-d]];
      if(max>4)failures.push([j,d,max]);
    }
    if(d<63)row=row.slice(1).map((v,i)=>abs(row[i],v));
  }
  return {failures,sync,nodes:nodes.size};
}
const safe=verify(true), free=verify(false);
if(safe.failures.length||JSON.stringify(free.failures)!=="[[98,1,6],[98,2,6]]"
   ||safe.sync!==33||free.sync!==33||safe.nodes!==479||free.nodes!==483)
   throw Error(JSON.stringify({safe,free}));
console.log({safe,free});
```

The [separate joined horizontal collar result](https://github.com/eliottcassidy2000/math/blob/572b2450bd8f92b01b439cb97de033abcb9d2146/research/gilbreath_mixed_collar_sliding_cap_and_cooling_depth.md) prices different outputs: exact first cap-four dates for full rows. It is consistent for that task to need more marks than a fixed staggered guard covering only its selected cells. Neither computation provides the infinite depth-172 baseline.
