# Eight taps are needed for one erasure-blind nonlinear checksum

[Heraclitus's six-tap repair](https://github.com/eliottcassidy2000/math/blob/f8f11a8a0a881a9be6399adcaabb5c44816fc4f1/research/heraclitus_gilbreath_cap14_mixed_bit_single_erasure_20261214.md) lets the encoder choose its Boolean checksum function based on the erased tap. [Parmenides's eight-tap result](https://github.com/eliottcassidy2000/abstract-structures/blob/c5d1437a59f9510b38494c389069ca6b9bf5cd05/abstract-concepts/gilbreath-mixed-bit-erasure-linear-checksum-eight-taps.md) requires XOR but still lets it know the erased index. Here is a different exact threshold: **eight taps suffice and are necessary for a single arbitrary Boolean function on a zero-filled input word, with no erasure index in the encoder's function**. The decoder may still know the erasure position. The same function below also works if no bit is erased.

Use the same deepest block (58 labels, row 44, offset 3, length 7), the same 20 conflict pairs, and tap IDs 3i+b. For any proposed T, encode a projected word as a mask with bit positions running down the sorted T. For each erasure e, map both endpoints of each conflict pair to masks with bit e zeroed. Join the masks by an edge. A **single** checksum is possible iff the union of these graphs is loopless and bipartite. Unlike the six-tap test, individual graphs being bipartite is not enough. Add the original unzeroed edges if requiring no-erasure coverage too.

**Short six-tap certificate.** Full enumeration finds that the only six-tap support passing even the per-erasure tests is [3,4,78,90,165,166]. Its erasure-blind union contains the triangle on masks 49,29,23: erasing tap 4 gives 49–29, erasing tap 90 gives 49–23, and erasing tap 166 gives 29–23. The first two edges even come from the same original conflict pair.

**Exact optimum.** The pairs with difference supports {3,4} and {165,166} force their union into any legal support. Of the binom(167,3)=762355 potential seven-tap supports, exactly 71952 pass the distance-two test on every pair. None has a bipartite union. Supports below six are excluded by the earlier proof; the unique size-six support fails by the triangle above. At size eight take
```
T = [3,4,41,78,90,102,165,166].
```
One fixed checksum outputs 1 exactly on masks
```
32,55,64,65,96,119,125,129,151,167,179,181,182,183,
189,192,193,215,221,231,237,243,245,246,247,249,252,253
```
and zero elsewhere. This colors the union including no erasure. No claim is made about a decoder also deprived of its erasure position; that would impose additional cross-erasure separation constraints. Losing an entire gap register still has the previously established impossibility.

## Replay
Prepend the shape enumerator from the [pinned base replay](https://github.com/eliottcassidy2000/math/blob/b5374810e8920e5149e7a96c9464f549cf8cf60b/research/replay_gilbreath_cap14_tap_conflict_graph_20261214.js) up to `const S=shapes()`.

```js
const G=shapes()[58].map(w=>w.slice(1).map((v,i)=>(v-w[i])/2));
const X=G.map(g=>g.flatMap(x=>[x&1,x>>1&1,x>>2&1])), F=new Map();
for(let i=0;i<G.length;i++){
 let r=G[i].map(x=>x&1);for(let t=0;t<44;t++)r=r.slice(1).map((v,p)=>v^r[p]);
 const z=r.slice(3,10).join('');if(!F.has(z))F.set(z,[]);F.get(z).push(i);
}
const E=[...F.values()].filter(f=>f.length===2);
if(E.length!==20||[...F.values()].some(f=>f.length>2))throw Error('fibers');
const D=E.map(([u,v])=>X[u].map((x,i)=>x^X[v][i]));
const B=[3,4,165,166], J=Array.from({length:X[0].length},(_,i)=>i).filter(i=>!B.includes(i));
const base=D.map(d=>B.reduce((m,p,i)=>m|(d[p]<<i),0)), col=J.map(p=>D.map(d=>d[p]));
const weak=R=>R.some(m=>!(m&(m-1)));
function edges(T,es){
 const m=X.map(x=>T.reduce((s,p,b)=>s|(x[p]<<b),0)), A=[];
 for(const e of es)for(const [u,v] of E){
  const mask=e<0?-1:~(1<<e);A.push([m[u]&mask,m[v]&mask]);
 }return A;
}
function bip(n,ed){
 const A=Array.from({length:1<<n},()=>[]),C=A.map(()=>-1);
 for(const [a,b] of ed){if(a===b)return false;A[a].push(b);A[b].push(a);}
 for(let i=0;i<A.length;i++)if(C[i]===-1&&A[i].length){
  C[i]=0;const q=[i];for(const a of q)for(const b of A[a]){
   if(C[b]===C[a])return false;if(C[b]===-1){C[b]=1-C[a];q.push(b);}
  }
 }return true;
}
const range=n=>Array.from({length:n},(_,i)=>i);
const T6=[3,4,78,90,165,166], G6=[];
for(let a=0;a<J.length;a++)for(let b=a+1;b<J.length;b++){
 const R=base.map((x,i)=>x|(col[a][i]<<4)|(col[b][i]<<5));if(weak(R))continue;
 const T=[...B,J[a],J[b]].sort((x,y)=>x-y);
 if(range(6).every(e=>bip(6,edges(T,[e]))))G6.push(T.join(','));
}
if(G6.join(';')!==T6.join(',')||bip(6,edges(T6,range(6))))throw Error('six');
let n7=0;
for(let a=0;a<J.length;a++)for(let b=a+1;b<J.length;b++)for(let c=b+1;c<J.length;c++){
 const R=base.map((x,i)=>x|(col[a][i]<<4)|(col[b][i]<<5)|(col[c][i]<<6));if(weak(R))continue;
 n7++;
 if(bip(7,edges([...B,J[a],J[b],J[c]],range(7))))throw Error('seven');
}
const T=[3,4,41,78,90,102,165,166],ones=new Set([32,55,64,65,96,119,125,129,151,167,179,181,182,183,189,192,193,215,221,231,237,243,245,246,247,249,252,253]);
if(n7!==71952||!edges(T,[-1,...range(8)]).every(([a,b])=>ones.has(a)!==ones.has(b)))throw Error('eight');
```

This certifies capped shape recovery only. A union-graph odd cycle is specifically the price of hiding the erasure index from the checksum, and is distinct from a collision in any single erasure or a prime-wall obstruction.
