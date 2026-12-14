# Homogeneous predecessor context clears the entire deepest suffix collision set

Use the atlas [half-lattice Pascal erasure card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-half-lattice-pascal-erasures.md) to keep the trusted binary block separate from raw auxiliary taps. [The predecessor transport note](https://github.com/eliottcassidy2000/math/blob/78faee0589e7900dc1eb0452d3b53a432535c10c/research/gilbreath_cap14_suffix_hazard_predecessor_transport_20261214.md) proves that no collided pair in the deepest 58-label cap-14 mode-2 block can accept a *common* homogeneous predecessor. The exact census yields a stronger fact: **no collided pair has two extendable endpoints, even when allowed different homogeneous predecessors**.

There are 18 admissible 59-label shapes (full gaps are positive even, at most 14, with successive gap differences having absolute residue 2 modulo 3; all odd prime wheels are checked). Strip the first gap and normalize the suffix labels by translation. The 18 suffixes are distinct; prepend half-gaps are distributed as 1 once, 2 fourteen times, 3 three times. The old 7-bit block at depth 44, offset 3, distinguishes all 18 full 59-label shapes. Thus the predecessor itself is not needed as a separate read: merely conditioning on existence of a homogeneous predecessor removes the collisions. By contrast, large or mode-changing old gaps fall outside this reduction.

## Exact contiguous-block costs

Among all depths and offsets in the adjacent-XOR diagram on the suffix, the smallest noiseless contiguous block has width **7** and the deepest adequate row is **45** (offsets 0 through 4 work there). To tolerate one identified erased bit *inside the block*, the minimum contiguous width rises to **10**. The deepest adequate block again lies at depth **45**, this time at offset **2**. Here the criterion is minimum pairwise Hamming distance at least two. Minimum-width erasure blocks occur exactly at (depth,offset) = (42,2), (43,0/1/2/3), (44,1), (45,2). Depth is counted from half-gap parity, not from the labels.

## Replay

Prepend the shape enumerator from [the pinned census](https://github.com/eliottcassidy2000/math/blob/b5374810e8920e5149e7a96c9464f549cf8cf60b/research/replay_gilbreath_cap14_tap_conflict_graph_20261214.js) up to its main `const S=shapes()` line. Each 59-label candidate enumerated there is admissible for all primes (primes above 59 cannot be filled). This version scans the homogeneous bank directly instead of testing each candidate predecessor against the 58-label bank.

```js
const S=shapes(), assert=p=>{if(!p)throw Error("certificate")};
const J=S[59].map(w=>w.slice(1).map((x,i)=>(x-w[i])/2));
assert(J.length===18 && [1,2,3].map(y=>J.filter(g=>g[0]===y).length).join()==="1,14,3");
let rows=J.map(g=>g.slice(1).map(x=>x&1));
assert(new Set(rows.map(r=>r.join(""))).size<=18);
let best=[Infinity,Infinity], deepest=[-1,-1], events=[], noiselessAt44=false;
for(let d=0;rows[0].length;d++){
 const n=rows[0].length;
 const D=rows.flatMap((a,i)=>rows.slice(i+1).map(b=>{
  let s=[0];a.forEach((x,j)=>s.push(s.at(-1)+(x^b[j]))); return s;
 }));
 for(let k=1;k<=n;k++)for(let j=0;j+k<=n;j++){
  const distance=Math.min(...D.map(s=>s[j+k]-s[j]));
  if(d===44&&k===7&&j===3)noiselessAt44=distance>=1;
  for(let t=0;t<2;t++)if(distance>=t+1){best[t]=Math.min(best[t],k);deepest[t]=d;}
  if(k===10&&distance>=2)events.push([d,j]);
 }
 rows=rows.map(r=>r.slice(1).map((b,i)=>b^r[i]));
}
assert(noiselessAt44 && best.join()==="7,10" && deepest.join()==="45,45");
assert(JSON.stringify(events)==="[[42,2],[43,0],[43,1],[43,2],[43,3],[44,1],[45,2]]");
```

Only wheel-admissible finite shapes are asserted; actual prime occurrence and transport to the prime-2 wall are not claimed.