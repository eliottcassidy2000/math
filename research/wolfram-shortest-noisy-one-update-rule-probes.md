# Shortest noisy one-update probes for a binary cellular rule

A finite chosen seed can expose the truth table of an unknown binary local rule from one update on the integer line. This is a different observable from the fixed-singleton Rule 30 prize. Put m equal to the length of the local neighborhood (m=3 for elementary Wolfram rules), and let L=2^m−1 count its nonzero words. The seed is zero outside its support. Its span counts from its first to last 1 inclusive. Read sites may include exterior zeros of the seed; the unknown output on the all-zero neighborhood is tested separately using exterior sites.

**Independent faults.** The exact least span to withstand t wrong reports and e flagged erasures is

    (2t+e+1)L − m + 1.

The elementary clean case has span 5 (e.g. `10111`). One wrong report gives span 19, for example `1011100101110010111`, and the clean case for an arbitrary width is 2^m−m.

**One burst with no other faults.** If the adversary may erase the reports in any interval of b consecutive lattice positions, b≥1, the exact least span is

    max(2L, L+b) − m + 1.

For m=3 this is 12 through b=7 and then b+5. For a ten-site outage, for example, span 15 suffices. Exterior all-zero test sites in this construction are themselves spaced at least b apart.

## Independent-fault proof

Any two truth tables differing on only one neighborhood word differ exactly at the sites that expose it. Its multiplicity must therefore be at least d=2t+e+1: otherwise erase up to e differing sites and split the remaining differences between two error patterns of size at most t. Conversely every word with at least d distinct reports can be decoded by majority after erasures. A seed of span n has only n+m−1 windows intersecting its support span, so at most n+m−1 sites can expose a nonzero word. This proves n≥dL−m+1.

For attainment use the directed de Bruijn graph: vertices are binary words of length m−1 and each length-m word is the arc from its prefix to its suffix. Delete the all-zero loop and take d copies of each remaining edge. Every vertex has equal indegree and outdegree, and deleting a loop does not affect connectivity. An Euler tour based at 0^(m−1) yields a word with exactly dL nonzero windows and no zero windows on the tour. The explicit linear spelling begins with m−1 zeros and ends with m−1 zeros; the first appended bit is 1 and the last 1 is immediately before the final m−1 zeros. Discard the two exterior padding strings to obtain span dL−m+1. The omitted all-zero report is available at any sufficiently far exterior point, so it costs no span.

## Burst proof

Each nonzero word must appear at least twice. The first occurrence of the last new word is at position at least L−1 within the dense list of n+m−1 windows, counted from zero. Some other occurrence of that word must be at distance at least b from it; otherwise all its reports can be erased by one interval of length b starting at its first occurrence. Thus the window count is at least both 2L and L+b. For attainment take an Euler tour with one copy of each nonzero edge, pause at the all-zero vertex for max(0,b−L) repetitions of the all-zero loop, then repeat the same tour. Each nonzero word then has two occurrences separated by exactly max(b,L). The zero-loop pause is *inside* the seed and is charged to the span, unlike the exterior padding.

This is an exact distance statement for independent reports or for one physical burst, separately. Overlap of the input windows is allowed and does not represent extra output reports. For comparison, the [Rule 218 mixed-seed theorem](https://github.com/eliottcassidy2000/math/blob/272f520d6030ee609ee68d3e42ef5f09420065b4/research/rule218-all-finite-seeds-parity-contact.md) waits for one distinguishing neighborhood along a dynamical orbit. The chosen probe instead forces every neighborhood in one row. Neither gives balance or time complexity for Rule 30's fixed singleton center.

## Replay

The code checks 108 banks through neighborhood width nine, including the exact multiplicities and burst spacing.

```js
function circuit(m){
 const V=1<<(m-1),top=V-1,used=new Set(),stack=[[0,-1]],rev=[];
 while(stack.length){
  const [v,incoming]=stack.at(-1);
  const edge=[2*v,2*v+1].find(e=>e!==0&&!used.has(e));
  if(edge===undefined){stack.pop();if(incoming>=0)rev.push(incoming&1);}
  else{used.add(edge);stack.push([edge&top,edge]);}
 }
 return rev.reverse().join("");
}
function windowList(m,seed){const s="0".repeat(m-1)+seed+"0".repeat(m-1);
 return Array.from({length:s.length-m+1},(_,i)=>parseInt(s.slice(i,i+m),2));}
let checks=0;
for(let m=1;m<=9;m++){
 const L=2**m-1,w=circuit(m),trim=s=>s.slice(0,s.length-m+1);
 if(w.length!==L)throw Error(m);
 for(let d=1;d<=8;d++){
  const seed=trim(w.repeat(d));
  const x=windowList(m,seed),n=new Uint16Array(L+1);for(const a of x)n[a]++;
  if(seed.length!==d*L-m+1||n[0]||n.slice(1).some(c=>c!==d))throw Error([m,d]);checks++;
 }
 for(const b of [1,L,L+1,2*L+3]){
  const seed=trim(w+"0".repeat(Math.max(b-L,0))+w);
  const x=windowList(m,seed),p=Array.from({length:L+1},()=>[]);
  x.forEach((a,i)=>p[a].push(i));
  if(seed.length!==Math.max(2*L,L+b)-m+1||
     p.slice(1).some(a=>a.length!==2||a[1]-a[0]<b))throw Error([m,b]);checks++;
 }
}
console.log(checks,circuit(3));
```
