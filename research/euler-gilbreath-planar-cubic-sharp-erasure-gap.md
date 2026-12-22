# Exact local price of a cube port under erasures
In [Kaczynski's planar cubic prism replacement](https://github.com/eliottcassidy2000/math/blob/c8ef0eae55235c013caa11c3989c497d5edf7c90/research/gilbreath-regular-bipartite-online-erasure-gap.md), there are m cube-minus-vertex gadgets and dm/2=3m/2 links. The local blocks have a sharp erasure price, computed below; the connected guarantee is not determined here.

For the lower guarantee use just m gadgets and ignore their links. There is one local adaptive policy, independent of the budget assigned to that gadget, whose guaranteed pair profile for local erasures d=0,...,9 is (3,3,2,2,2,1,1,1,1,0). In particular each one-unit loss from three pairs costs at least two local erasures. A second, independent strategy reads a fixed perfect matching of the full graph, but that alone is not sharp here.

**Conclusion:** the local profile gives only 3m−floor(e/2) at e=7m/2, not 2m. What it does give exactly is the matching game of the disconnected cube-minus-vertex blocks. For m blocks, the first loss costs 2 erasures, the next costs 3 more, and the third costs 4 more. The adversary can choose these prices up front block by block, using the local minimax table; querying the blocks in any order cannot circumvent the separate budgets. The observer gets the matching lower bound by the simultaneous local policy. For the connected cubic construction, the local calculation strengthens the general lower guarantee but does not settle 2m.

## Reproducible certificate
F is the exact local minimax at known budget. C asks for a single policy meeting the whole target vector at once: a success subtracts one from every target, and an erasure shifts the vector by one. The latter check is essential for unknown budget allocation. At e=7m/2 (m even), the local costs imply that at most m first losses and floor(m/2) second losses can be bought in the maximizing allocation. Thus ignoring all links guarantees at least 3m/2 pairs in the connected graph, versus the upper bound 2m.

```js
const edges=[];
for(let a=1;a<=7;a++)for(let b of [a^1,a^2,a^4])if(b>a)edges.push((1<<a)|(1<<b));
const full=511,M=new Map(),N=new Map();
const accept=(D,i)=>edges.reduce((S,w,j)=>w&edges[i]?S&~(1<<j):S,D);
function F(D,k){
  const key=D+":"+k;if(M.has(key))return M.get(key);
  let v=0;
  for(let i=0;i<9;i++)if(D>>i&1)v=Math.max(v,
    Math.min(1+F(accept(D,i),k),k?F(D^(1<<i),k-1):Infinity));
  M.set(key,v);return v;
}
function C(D,prof){
  if(prof.every(x=>x<=0))return true;
  const key=[D,...prof].join();if(N.has(key))return N.get(key);
  let ok=false;
  for(let i=0;i<9;i++)if((D>>i&1)&&
    C(accept(D,i),prof.map(x=>x-1))&&C(D^(1<<i),prof.slice(1))){ok=true;break;}
  N.set(key,ok);return ok;
}
const profile=Array.from({length:10},(_,k)=>F(full,k));
if(String(profile)!=="3,3,2,2,2,1,1,1,1,0"||!C(full,profile))throw Error("replay");
```
