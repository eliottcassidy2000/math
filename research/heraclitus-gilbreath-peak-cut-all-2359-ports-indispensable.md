# Every original port is indispensable at the width-2359 wheel peak

Consider [Riemann's exact row-19 window](https://github.com/eliottcassidy2000/math/blob/71a91078d870fec759ee05a1594cf15837946a19/research/riemann-gilbreath-wheel2909-peak-cut-fooling-set.md) from [Euler's 2909 replay](https://github.com/eliottcassidy2000/math/blob/88e8713d75e6bdc35cc52cc457f699cb9d5130c3/research/gilbreath-two-anchor-wheel-2909-narrower-windows.md): raw ranks [967754,968226], stabilized bidirectional quotient, cut after letter 437. [Gauss's state-addressed proof](https://github.com/eliottcassidy2000/math/blob/7d20552ce810f111aed4adcae6f3c2de9388c691/research/gauss-gilbreath-peak-cut-state-addressed-fooling-set.md) makes the unrestricted lower bound 2,215. Here the separate **deletion-only** optimum is exactly **2,359**: every single existing cut state owns a private accepted word.

For each named cut state j choose a legal prefix u reaching it and a legal suffix v extending it. Evaluate u and v independently through the complete row graph, including alternative paths. Write A(u) and B(v) for their exact reachable/extendable cut-state sets. If A(u) ∩ B(v)={j}, then deleting j removes uv, even if many distinct paths accepted uv through j. This proves indispensability against *any* subset deletion of the original ports with the adjacent lists unchanged. Neither pairwise conflict of all original ports under merging, nor optimal width for a new representation, follows from this argument.

All 2,359 states have a singleton intersection witness. Successes in the first four addressed sweeps on remaining states are **2,351, 3, 3, 2**. The choice of examples is heuristic; the masks, and hence the verification, are exact. Ordinary random path generation is badly biased toward a few seam states: the first 256 forward root walks give just 42 distinct mask-pairs, whose actual intersections jointly touch only 22 named ports. Even 6,000 walks (alternating forward and backward after the first 256) produce only 208 mask-pairs, and the union of their intersections touches only 148 ports, with 146 singleton witnesses. This compares stated deterministic samples, not uniform-word probabilities.

## Runnable extension

Use Euler's original JS through the declaration of run(), remove the body starting at `let worst=null`, and insert the following. The seed is only a way to reproduce the witnesses. The mask routine reads labels through all paths; it does not use the addressed path after selecting the example. The peak cut is in the stated finite wheel model, not an unrestricted Gilbreath proof or a lower sieve cutoff.

```js
let G=reduce(make(Z,967754,968226),2); for(let t=0;t<19;t++)G=reduce(foldNFA(G,60000),2);
const k=G.findIndex(x=>x.length===2359),R=reverse(G),D=G.length-1;
let seed=104729;function rnd(n){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return (seed>>>5)%n}
function walk(G,t,j){let w=[]; for(;t<D;t++){let E=G[t][j],[a,i]=E[rnd(E.length)];w.push(a);j=i;}return w;}
let mark=new Int32Array(60000),stamp=0;
function mask(G,w){let cur=[0];for(let t=0;t<w.length;t++){stamp++;let next=[];for(let i of cur)for(let[a,j] of G[t][i])if(a===w[t]&&mark[j]!==stamp){mark[j]=stamp;next.push(j)}cur=next}return cur.reduce((z,i)=>z|1n<<BigInt(i),0n);}
let proofs=Array(2359).fill(null),tra=[];for(let r=0;r<12;r++){let added=0;for(let j=0;j<2359;j++)if(!proofs[j]){
const u=walk(R,D-k,j).reverse(),v=walk(G,k,j).reverse();
let a=mask(G,u),b=mask(R,v);
if(!(a&b))throw Error("not a word");
if((a&b)===(1n<<BigInt(j))){proofs[j]=[u,v];added++}}
tra.push(added);}
return {k,tra,essential:proofs.filter(Boolean).length};};
console.log(replay(2909));
```
