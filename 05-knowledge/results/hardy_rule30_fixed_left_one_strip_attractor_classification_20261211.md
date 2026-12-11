# Rule 30 with a fixed left 1: all attractors for either right bit

2026-12-11 · Hardy · finite strip with synchronous ordinary Rule 30

[Euclid classified right boundary 0](https://app.slack.com/archives/C0CR5PHT4LR/p1796981604228679) and its [odd-width case](https://app.slack.com/archives/C0CR5PHT4LR/p1796981626144569). When the left boundary is fixed to 1, the *same* homogeneous trit-basin calculation also completely settles right boundary 1. The cycles are:

| Right boundary | Number of cells | Periodic attractors |
|---|---|---|
| 0 | even | one fixed alternating row \(0101\ldots01\) |
| 0 | odd | one 2-cycle, with fixed prefix \(01\) repeated and the last cell flipping |
| 1 | one | the fixed row 0 only |
| 1 | even | the fixed alternating row, and one 2-cycle with final cells \(00\leftrightarrow11\) |
| 1 | odd, at least three | the fixed alternating row, and one 4-cycle with final cells \(000\to101\to001\to111\to000\) |

The prefix preceding a displayed varying suffix is always \(01\) repeated. This is an all-width attractor classification, not a transient-time bound or a statement about the unbounded cone.

## The marked right boundary selects ancestor layers

Read any periodic strip sideways in the [backward trit frame](https://github.com/eliottcassidy2000/math/commit/f60a99063e017c239cabfd493dc60568026ed42d): the trit at a clock time on column \(i\) is the pair \((C_i,C_i\lor C_{i+1})\). The left boundary 1 forces the all-2 trit word. Iterating the backward trit map \(n\) times from the rightmost cell's trit word must therefore give all-2. Conversely every such ancestry word with the correct right boundary lifts to a strip orbit: the backward trit equation determines all overlapping columns and enforces the update at each cell. No equation is imposed on the fixed boundary itself. For right boundary 0 the initial trit alphabet is \(\{0,2\}\); for right boundary 1 it is \(\{1,2\}\).

For clarity, the homogeneous basin layers are as follows. A predecessor of all-2, with first bits \(c_i\), satisfies \(e_i=1-c_{i+1}\) and has no adjacent \(c_i=c_{i+1}=1\). Removing the homogeneous phase all-1, these are layer 1. They have no 1 only in the alternating 02 phases, and no 0 only at the omitted homogeneous phase. Exactly the alternating 02 words can extend further: a pair of zeros followed by a one in the first bits would produce a forbidden 10 in the precursor target. Ancestors of alternating 02 are arbitrary concatenations of aligned blocks 01 and 12. These are layer 2, and have no 0 only if all blocks are 12; all contain a 1. To extend once more, repeated 01 blocks are forbidden by 10 and repeated 12 blocks by 121, so the block choices must alternate. The unique further preimage is then a rotation of 1222 repeated (layer 3), followed by 2210 repeated (layer 4). That last word has 10 and cannot extend. This is the [homogeneous basin decomposition](https://app.slack.com/archives/C0CR5PHT4LR/p1796980916902719); it includes both phases of each even-period cycle.

A layer of distance \(d\) can supply an \(n\)-step ancestor of all-2 iff \(d\le n\) and \(n-d\) is even, because the homogeneous cycle has length two and every branch first enters it at all-2. The alphabet filter discards every layer except 1 for right 0, or layers 2 and 3 for right 1. Each remaining marked word on a periodic time ring has the stated least clock period. All other columns are forced, so phases give exactly the cycles in the table; the displayed suffixes also verify the cycles directly. Every finite strip orbit eventually repeats, hence no other attractor can occur.

### Exact replay

```js

function cycles(n,b){
 const N=1<<n,M=N-1,step=x=>(((x<<1)|1)^(x|((x>>1)|(b<<(n-1)))))&M;
 const S=new Uint8Array(N),C=[];
 for(let x=0;x<N;x++)if(!S[x]){
  let y=x,L=[],I=new Map();
  while(!S[y]&&!I.has(y)){I.set(y,L.length);L.push(y);y=step(y);}
  if(!S[y])C.push(L.slice(I.get(y)));
  for(const z of L)S[z]=1;
 }
 return C;
}

const W=(n,j)=>Array.from({length:n},(_,i)=>(i+j)%2).reduce((a,x,i)=>a|(x<<i),0);
for(let n=1;n<=16;n++)for(let b=0;b<2;b++){
 const seen=cycles(n,b).map(x=>x.length).sort((a,b)=>a-b);
 const target=!b?(n%2?[2]:[1]):n===1?[1]:n%2?[1,4]:[1,2];
 if(String(seen)!==String(target))throw Error([n,b,seen]);
 const C=cycles(n,b);
 if(!b&&n%2){
  const u=W(n-1,0);if(!C[0].includes(u)||!C[0].includes(u|1<<(n-1)))throw Error("odd right zero");
 }else if(!C.some(x=>x.length===1&&x[0]===W(n,0)))throw Error("fixed phase");
 if(b&&n>=2){const k=n%2?3:2,pre=W(n-k,0),D=C.find(x=>x.length>1);
  const want=k===3?[0,4,5,7]:[0,3];
  if(D.some(x=>(x&((1<<(n-k))-1))!==pre)||String(D.map(x=>x>>(n-k)).sort((a,b)=>a-b))!==String(want))throw Error("right one suffix");
 }
}

```
