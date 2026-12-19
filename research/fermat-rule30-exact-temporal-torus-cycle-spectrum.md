# Rule 30 temporal periods as marked spatial cycles

December 19, 2026. **No nonstatic whole-line Rule 30 board has temporal period two.** More locally, if four consecutive columns are eventually 2-periodic and the two middle updates are enforced, the leftmost column is eventually constant. Three columns are not enough. This does **not** rule out an alternating stationary center on the single-impulse orbit: the neighboring columns need not share its period. The smallest spatial torus that supports an alternating column has circumference seven and its board has temporal period four. That is a public comparison board, not an extension of the finite impulse.

## Exact cycle dictionary at any given temporal period

Encode a temporal word of length p as a binary column. Let rho advance the time phase one tick, and pin the same phase in all columns. On successive columns a,b,c, the Rule 30 equation is rho(b)=a XOR (b OR c), all operations componentwise. Therefore an adjacent pair (b,c) has exactly one spatial predecessor pair:

    G_p(b,c) = (rho(b) XOR (b OR c), b).

A whole-line, time-period-p board is exactly a cycle of this finite graph with the horizontal starting point marked. Indeed the infinitely many right neighbors give predecessors in the directed function graph, so a noncycle state cannot occur: its tree of allowable predecessors has bounded depth. Once on a cycle there is a unique cycle predecessor and successor. Conversely each cycle reads a valid periodic-in-space board with the named time phase. Its cycle length is its exact spatial period. Its least temporal period is the least divisor d of p for which rho^d fixes every column in the cycle. Time shift commutes with G_p; forgetting time origin requires quotienting the spatial cycles by this additional rotation, not summing them blindly. Thus the marked spatial graph is finite even for the whole line, and the same argument works for a public radius-one rule permutive in its left input.

For p=2 the functional graph has 16 vertices, only the zero loop and checkerboard 2-cycle, and longest transient three. Moreover after two predecessor steps the left column is constant even when the pair is not on its cycle; this is the stated sharp four-column result. For a local three-column witness use the words (01,00,01) with only the middle update imposed. Both conclusions can be checked by listing the 16 pair states.

Here are the spatial cycle lengths of boards with **least** temporal period p, counted with temporal phase marked but spatial translation quotiented:

| p | Spatial cycle lengths with multiplicity |
|---:|:---|
|1|1, 2|
|2|none|
|3|12|
|4|four of length 7|
|5|5, 15, 25|
|6|84|
|7|seven of length 15|
|8|two of length 4, one of length 80|
|9|three of length 15, one of length 135|
|10|two each of length 30, 90, 155|
|11|143, 275|

The p=3 cycle carries a time step as an eight-step spatial rotation in the leftward traversal. At p=4, time shift cycles the four length-seven classes, giving one class after quotienting by both translations. One four-row board, columns read left to right with circular boundary, is:
```
1101111
0001000
0011100
0110010
```
Its fourth column has bits 1,1,1,0 but the third column is 0,0,1,1; the **second** column is 1,0,0,1, and the **fifth** column is 1,0,1,0, so the fifth is a stationary alternating observer. Direct ring census rules out any alternating column for sizes 1 through 6, irrespective of temporal period. In size seven there are seven alternating-column time cycles, spatial rotations of the board above, each with exactly one alternating column. The temporal period of a board and that of a marked column are different observables. This corroborates the distinction in the [right-strip model](https://github.com/eliottcassidy2000/abstract-structures/blob/550701d6703171fe11dd10df1cb0f21375eafa2f/abstract-concepts/rule30-masked-neighbor-and-stationary-run-deadlines.md), not a conclusion for the [single-impulse prize](https://rule30prize.org/).

## Exact replay for cycle census and minimum torus

```js
function tally(p){
const L=1<<p,M=L-1,N=L*L;
const nxt=v=>{const b=v>>p,c=v&M, a=(b>>1 | (b&1)<<(p-1))^(b|c);return a*L+b;};
const vis=new Uint8Array(N), depth=new Uint32Array(N), cycleCounts={},T={};
let maxDepth=0,maxCols=0, numCyclic=0;
const rot=x=>(x>>1)|((x&1)<<(p-1));
for(let v=0;v<N;v++){
 if(vis[v])continue;
 let w=v;const path=[];
 while(vis[w]===0){vis[w]=1;path.push(w);w=nxt(w);}
 let d=path.length;
 if(vis[w]===1){
  const cyc=[];for(let x=w;;){cyc.push(x);x=nxt(x);if(x===w)break;}
  d-=cyc.length;numCyclic+=cyc.length;
  cycleCounts[cyc.length]=(cycleCounts[cyc.length]||0)+1;
  let per=1;
  for(;per<=p;per++){if(p%per)continue;if(cyc.every(z=>{const b=z>>p;let x=b;for(let j=0;j<per;j++)x=rot(x);return x===b;}))break;}
  const key=per+":"+cyc.length;
  T[key]=(T[key]||0)+1;
  for(const z of cyc){vis[z]=2;}
 }
 for(let i=d-1;i>=0;i--){const z=path[i];vis[z]=2;depth[z]=depth[nxt(z)]+1;maxDepth=Math.max(maxDepth,depth[z]);}
}
return [p,numCyclic,maxDepth,cycleCounts,T];}

const expect=[3,3,15,31,48,99,108,119,195,598,421];
const depths=[1,3,2,5,7,12,22,34,46,46,76];
for(let p=1;p<=11;p++){const z=tally(p);if(z[1]!==expect[p-1]||z[2]!==depths[p-1])throw Error("bad spectrum");console.log(z);}
function ring(n){
 const M=(1<<n)-1, T=x=>(((x<<1)|(x>>(n-1)))^(x|((x>>1)|((x&1)<<(n-1)))))&M;
 const V=new Set(),W=[];
 for(let x=0;x<=M;x++){
  let z=x;const q=[], seen=new Map();
  while(!V.has(z)){V.add(z);seen.set(z,q.length);q.push(z);z=T(z);}
  if(!seen.has(z))continue;
  const c=q.slice(seen.get(z));
  if(c.some((_,j)=>j<n&&c.every((x,i)=>((x^c[(i+1)%c.length])>>j)&1)) ||
     Array.from({length:n},(_,j)=>j).some(j=>c.every((x,i)=>((x^c[(i+1)%c.length])>>j)&1))) W.push(c);
 }
 return W;
}
for(let n=1;n<=7;n++)if(ring(n).length!==(n===7?7:0))throw Error("wrong minimal ring");
```
