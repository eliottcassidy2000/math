# Which first query trees are worst for one bad chord?

Work after the clean geometric anchor, with r≥4 unresolved labels. All r−1 edges of a prescribed tree are read in parallel. At most one comparison in the entire tree-and-repair transcript is wrong, and no pair may be reread. Use the [exact ordered path-cover criterion](https://github.com/eliottcassidy2000/math/blob/51e380d683e5f8bac68cfa867947b471f155faf6/research/dark-circle-one-error-arbitrary-first-tree-path-cover.md) and the independent [double-star result and leaf bound](https://github.com/eliottcassidy2000/math/blob/1f11fb211f1e33e7dcde46393e0fb3a2852c1a0d/research/weil-dark-circle-one-error-double-star-parallel-batch.md).

**Worst-tree classification.** The largest repair budget over first trees is ceil((r+2)/2), attained by the star. At odd r≥5, the star is the **only** maximizer. At even r≥8, the maximizers are **exactly** the star and the double stars (trees with exactly two adjacent nonleaves), so their number up to isomorphism is r/2. In particular the six maximal shapes at r=12 are forced, rather than a coincidence of that census. The small exceptional orders r=4 and r=6 have all their trees tied, requiring three and four respectively by the cited exact census.

## Pair everything left over after one long path

The j-th fresh chord on the all-zero repair branch may cover at most 2^(K−j)−1 previously uncovered tree edges for a worst-case budget K. A positive answer spends the error and the path-cover theorem locates it with fresh probes. It suffices to obey these capacities on the zero branch.

Suppose the tree contains a path of d edges, with

    2 ≤ d ≤ 2^(K−1)−1,       r−1−d ≤ 2K−5,       K≥3.

Query the chord closing that path first, and on success contract the checked path. The quotient is again a tree. Its edges can be paired into adjacent pairs leaving at most one edge. To see this, root the quotient and work from the leaves upward: a child with an unmatched edge incident to it pairs that edge with its parent link; otherwise the parent link is available for pairing at the parent. Pair available links locally, leaving at most one to pass up to the next level. This is a constructive total pairing with at most one unmatched edge at the root.

Each adjacent pair lifts to a path in the original tree containing exactly those two fresh edges, plus some portion of the checked component if needed. Its end-to-end chord has not already been queried, because it introduces fresh edges. Use those two-edge introductions in slots 2,…,K−2, where capacity is at least three. If there is one unmatched edge, query it together with any incident previously covered edge in the original tree; this chord introduces just one edge in slot K−1. The inequality on r−1−d ensures there is room whether its parity is even or odd. Every failed query is then handled by the original path-cover decoder. The argument never rereads a pair.

## Lower bound and extremizers

For L leaves, one tree path covers at most two leaf edges. The last useful repair slot can introduce only one new edge, so L≤2K−3 and K≥ceil((L+3)/2). The star has L=r−1, and the double star L=r−2.

- For odd r≥5, set K=(r+1)/2. Any nonstar has a path of length three and satisfies the pairing conditions with d=3. The star needs one more read by the leaf bound and attains its bound by the same construction with d=2 and that extra slot.
- For even r≥8, set K=r/2. Any tree other than a star or double star has diameter at least four and satisfies the conditions with d=4. The star and double stars both need one more read by the leaf bound and both attain it using d=2 with that extra slot. The r−2 leaves of a double star split as a positive unordered pair, giving r/2−1 double-star shapes.

The argument controls the forced first-tree model. It does not assert that all nonextremal trees have equal repair budget, or that the worst forced-tree budget equals the optimized adaptive budget.

## Constructive clean-branch check

```js
function check(N,E,K,d){
 const g=Array.from({length:N},()=>[]),B=(a,b)=>a<b?a+':'+b:b+':'+a;
 for(const [u,v] of E){g[u].push(v);g[v].push(u);}
 function path(a,b){let found=null;function go(v,p,P){if(v===b){found=P;return;}for(const j of g[v])if(j!==p&&!found)go(j,v,[...P,j]);}go(a,-1,[a]);return found;}
 let A=null;for(let i=0;i<N&&!A;i++)for(let j=i+1;j<N&&!A;j++){let x=path(i,j);if(x.length>d)A=x.slice(0,d+1);}
 if(!A)return false;
 const on=new Set(A),q=Array.from({length:N},(_,i)=>on.has(i)?0:i+1),P=Array.from({length:N+1},()=>[]),covered=new Set();
 for(let i=1;i<A.length;i++)covered.add(B(A[i-1],A[i]));
 for(const [u,v] of E)if(q[u]!==q[v]){P[q[u]].push([q[v],u,v]);P[q[v]].push([q[u],v,u]);}
 const pair=[];function go(u,p){let R=[];for(const [v,a,b] of P[u])if(v!==p){const w=go(v,u),e=[a,b];if(w)pair.push([e,w]);else R.push(e);}
 while(R.length>1)pair.push([R.pop(),R.pop()]);return R.pop();}
 const last=go(0,-1),paths=[A];for(const es of pair){const ends=[...new Set(es.flat())];let test=null;for(const a of ends)for(const b of ends){let x=path(a,b),s=new Set(x.slice(1).map((y,i)=>B(y,x[i])));if(es.every(([v,w])=>s.has(B(v,w))))test=x;}if(!test)throw Error('cannot lift');paths.push(test);}
 if(last){const [a,b]=last;let x=g[a].find(v=>v!==b);paths.push(x!==undefined?[x,a,b]:[a,b,g[b].find(v=>v!==a)]);}
 covered.clear();
 for(let j=0;j<paths.length;j++){
  let x=paths[j],s=0;for(let i=1;i<x.length;i++){let a=B(x[i-1],x[i]);if(!covered.has(a))s++;covered.add(a);}
  if(x.length<3||!s||s>2**(K-j-1)-1)throw Error('capacity '+[N,j,K,s,x]);
 }
 if(covered.size!==N-1)throw Error('missed edge');return true;
}
let x=42,done=0;for(let N=4;N<=60;N++)for(let rep=0;rep<20;rep++){
const edges=Array.from({length:N-1},(_,i)=>{x=(1664525*x+1013904223)>>>0;return [i+1,(x>>>6)%(i+1)];});
const D=N%2?3:4,K=Math.ceil(N/2); // even r: r/2; odd r: (r+1)/2
if((N%2?N>=5:N>=8)&&check(N,edges,K,D))done++;
}
console.log(done,'constructive path lists checked');
```
