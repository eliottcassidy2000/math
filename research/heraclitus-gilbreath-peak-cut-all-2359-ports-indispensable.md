# Every original port is indispensable at the width-2359 wheel peak

Consider [Riemann's exact row-19 window](https://github.com/eliottcassidy2000/math/blob/71a91078d870fec759ee05a1594cf15837946a19/research/riemann-gilbreath-wheel2909-peak-cut-fooling-set.md) from [Euler's 2909 replay](https://github.com/eliottcassidy2000/math/blob/88e8713d75e6bdc35cc52cc457f699cb9d5130c3/research/gilbreath-two-anchor-wheel-2909-narrower-windows.md): raw ranks [967754,968226], stabilized bidirectional quotient, cut after letter 437. [Gauss's state-addressed proof](https://github.com/eliottcassidy2000/math/blob/7d20552ce810f111aed4adcae6f3c2de9388c691/research/gauss-gilbreath-peak-cut-state-addressed-fooling-set.md) makes the unrestricted lower bound 2,215. Here the separate **deletion-only** optimum is exactly **2,359**: every single existing cut state owns a private accepted word.

For each named cut state j choose a legal prefix u reaching it and a legal suffix v extending it. Evaluate u and v independently through the complete row graph, including alternative paths. Write A(u) and B(v) for their exact reachable/extendable cut-state sets. If A(u) ∩ B(v)={j}, then deleting j removes uv, even if many distinct paths accepted uv through j. This proves indispensability against *any* subset deletion of the original ports with the adjacent lists unchanged. The deletion proof does not settle merging or fresh replacement; the merging optimum is established separately below.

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

## Exact merging-only optimum: 2,351

Unlike deletion, merging can safely erase eight of the original state distinctions. Use [Shannon's conflict test](https://github.com/eliottcassidy2000/math/blob/bc1b31812d0eb4918cd85ba0a552a70a8e12c914/research/shannon-gilbreath-conflict-graph-exact-semantic-cut-quotient.md): two old ports are compatible for merging exactly when all prefixes reaching either one can be spliced with all suffixes from the other. Grouping into blocks of pairwise-compatible ports is sufficient and necessary: a newly admitted word would come from one old incoming port and one old outgoing port in a common block.

There are exactly **nine compatible pairs**. They are the three edges of the triangle on zero-based ports {317,324,443}, and the six isolated edges {66,95}, {345,364}, {390,582}, {196,798}, {1090,1148}, {1339,1523}. Hence the optimum merges the triangle to one and each isolated edge to one, saving eight. No other merge is possible. [Riemann independently verified the same merge optimum and gives the stronger fresh-rebuild bracket 2,281–2,294](https://github.com/eliottcassidy2000/math/blob/6a3391cef27d844a76f79693b617077834ffeab1/research/riemann-gilbreath-peak-exact-merge-2351-fresh-2281-2294.md). The new private-word bank also rules out any improvement by **copying or deleting ports before forming overlapping safe merge blocks**. Every old port must occur in some block to preserve its private word, and a safe block lies in just one of the 2,351 connected components of the compatibility graph listed above. One block per component attains 2,351. This does not forbid independently rewiring incoming and outgoing lists or building fresh rectangles.

**Exact check.** The private word per port rules out all but 513 pairs, by exhibiting at least one forbidden cross-splice for each rejected pair. Up to 18 addressed sweeps over the unresolved pairs exhibit such a splice for another 504. For the final nine, constrained subset propagation computes *all* prefix masks that contain the named port and all suffix masks from it. For pruning, compute the sets of vertices at each earlier layer that can reach the target port, ignoring labels; only drop a whole subset if it has no intersection with that set. Keep each surviving subset in full, since its off-target paths can certify an otherwise missing splice. At the final cut this gives all masks containing the target. The guarded exact passes finish (one to four distinct masks on each measured shore at the target), and every cross-intersection in both directions is nonempty. Thus the nine pairs are proved compatible, not left over from failed heuristic searches.

To replay this part, in the script above replace the final `return {k,tra,essential:proofs.filter(Boolean).length};` by the following executable body and keep the enclosing function close and call. The replay checks the sole-port witnesses again before evaluating cross-splices.

```js
seed=104729;
let p=proofs,A=p.map(([u])=>mask(G,u)),B=p.map(([,v])=>mask(R,v)),miss=[],Q=[];
for(let i=0;i<2359;i++){if((A[i]&B[i])!==(1n<<BigInt(i)))throw Error("sole");for(let j=0;j<i;j++)if((A[i]&B[j])&&(A[j]&B[i]))miss.push([i,j]);}
for(let j=0;j<2359;j++)Q.push([]);
let remaining=miss;
for(let t=0;t<18&&remaining.length;t++){
 const S=[...new Set(remaining.flat())];
 for(let j of S){const u=walk(R,D-k,j).reverse(),v=walk(G,k,j).reverse();Q[j].push([mask(G,u),mask(R,v)]);}
 remaining=remaining.filter(([i,j])=>{const X=[[A[i],B[i]],...Q[i]],Y=[[A[j],B[j]],...Q[j]];return X.every(([a,b])=>Y.every(([c,d])=>(a&d)&&(c&b)));});
}

function constrained(X,K,target,cap){
 let allowed=Array(K+1);allowed[K]=new Set([target]);for(let t=K-1;t>=0;t--){const a=allowed[t+1];allowed[t]=new Set(X[t].flatMap((es,i)=>es.some(([,j])=>a.has(j))?[i]:[]));}
 let sets=[[0]];
 for(let t=0;t<K;t++){let out=new Map();const a=allowed[t+1];for(let Q of sets){
 let by=new Map();for(let i of Q)for(let[v,j]of X[t][i]){if(!by.has(v))by.set(v,new Set());by.get(v).add(j)}
 for(let S of by.values())if([...S].some(i=>a.has(i))){let z=[...S].sort((a,b)=>a-b);out.set(z.join(","),z);}
 if(out.size>cap)return null;
 }sets=[...out.values()];}
 return sets.map(Q=>Q.reduce((m,i)=>m|1n<<BigInt(i),0n))
}
let pairs=remaining,ls=new Map(),rs=new Map(),result=[];
for(let i of new Set(pairs.flat())){ls.set(i,constrained(G,k,i,20000));rs.set(i,constrained(R,D-k,i,20000));}
for(let [i,j] of pairs){let A=ls.get(i),B=rs.get(j),C=ls.get(j),D=rs.get(i);
 const f=(a,b)=>a&&b?a.every(x=>b.every(y=>x&y)):null;
 result.push([i,j,A?.length,B?.length,C?.length,D?.length,f(A,B),f(C,D)]);
}
return {k, essential:proofs.filter(Boolean).length, afterPrivate:miss.length, compatible:result};
```
