# A shared gap costs either zero or one extra adaptive read

Combine [one-gap interval gluing](https://github.com/eliottcassidy2000/math/blob/f8393897c12ed9836a0ae445cfbba5c2d388314c/research/weil_gilbreath_residue_span_overlap_interval_20261214.md) with [Lagrange's adaptive span-fiber reads](https://github.com/eliottcassidy2000/math/blob/1e7d0283f60070e555c8e9cdf906ef3f8e3fc496/research/gilbreath_span_fiber_exchange_graph_and_adaptive_advantage_20261214.md). Keep the two measured strip totals and their local oriented residue constraints. The only overlap is one gap w. Count coordinate queries needed for worst-case exact reconstruction, not the arithmetic complexity of designing a decision tree.

For each feasible value z of w let A_z,B_z be the two fibers with the common gap already pinned. Let d(A) be the minimum worst-case adaptive depth on a finite set A. Put

    L = max_z (d(A_z)+d(B_z)).

Then the glued fiber F has L≤d(F)≤L+1, and both cases occur on actual consecutive-prime measurement examples. The theorem applies with any additional pins inside either chart; neither example below assumes a pinned height-five birth.

Proof. For fixed z, the unshared coordinates form the Cartesian product A_z×B_z. Adaptive coordinate depth is additive on Cartesian products: running both optimal trees gives one inequality; for the other, at each choice of coordinate an adversary answers so the affected factor's remaining optimal depth drops by at most one (by the recurrence defining its optimal depth). Independence preserves the other factor. This works even when the next query is picked using answers from both factors. Restrict an arbitrary global strategy to one z for the lower bound L. For the upper bound, read w first and run the two corresponding optimal trees. If the value is already known, there is no extra cost. The same argument works for arbitrarily many charts sharing only w, or for a larger separator where the upper surcharge is at most its number of queried coordinates and fixing it leaves independent fibers.

## Both prices realized by consecutive-prime span data

Use prime residues mod 6, so half-gap modulus 3, and measure each overlapping chart separately. The potential lifts listed below are abstract integers; only the given input prime packet is claimed actual.

- No extra read: primes (271,277,281,283,293,307,311); chart lengths four and three in half-gaps, with half-spans 11 and 14. The three glued vectors are (3,2,1,5,1,8), (3,2,1,5,4,5), (6,2,1,2,1,11). Index the gaps from one. Gap six alone distinguishes all three values. The common port (gap four) is thereby recovered without reading it. L=1.
- One extra read: primes (89,97,101,103,107,109,113,127); chart lengths four and four, with half-spans 9 and 12. The three glued vectors are (1,2,1,5,1,5,1), (1,5,1,2,1,5,4), (1,5,1,2,1,8,1). No coordinate takes three distinct values, so one read cannot distinguish the lifts; two suffice. Once the common port (gap four) is given, one read is enough even in the two-element branch. Again L=1.

Thus measuring a separator first is not always optimal, but loses at most one query for this interface. This is not a height-five wall exclusion, nor a claim about actual consecutive-prime realization of the alternatives. The conceptual bridge is from [marked residue intervals](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/one-gap-interval-gluing-of-measured-residue-strips.md) to [fixed lifts as order ideals](https://github.com/eliottcassidy2000/math/blob/e05fb4a8b8f8a94a3cc2fb9e7cd1734657bd3b3c/research/gilbreath_marked_bridge_span_ideal_lattice_20261214.md) and the archive's [boundary-state separation for finite continuation](https://github.com/eliottcassidy2000/math/blob/a38d1ec6c60ee166916ed0f5c3a97518cf3ef0b7/session197/two-port/PROOF.md): a price can factor after retaining a named port, even if the unconditioned alternatives do not factor.

```js
function search(N=250000){
 const sieve=new Uint8Array(N+1),P=[];for(let q=2;q*q<=N;q++)if(!sieve[q])for(let i=q*q;i<=N;i+=q)sieve[i]=1;for(let i=5;i<=N;i+=2)if(!sieve[i])P.push(i);
 const G=P.slice(1).map((v,i)=>(v-P[i])/2);
 const mod=(x,m)=>(x%m+m)%m;
 function rows(g,m){
  let S=g.reduce((a,b)=>a+b),r=g.map(x=>mod(x-1,m)+1), dirs=g.slice(1).map((x,i)=>mod(x-g[i],3));
  const a=[],out=[];
  function go(i,T){
   if(i===g.length){if(!T)out.push(a.slice());return;}
   for(let v=r[i];v<=T;v+=m){if(i&&(dirs[i-1]===1?a[i-1]>=v:a[i-1]<=v))continue;a[i]=v;go(i+1,T-v);}
  }
  if(!dirs.includes(0))go(0,S);return out;
 }
 function rank(R,ix){
  if(R.length<2)return 0;
  let best=Infinity;
  for(const j of ix){const groups=new Map();for(const a of R){if(!groups.has(a[j]))groups.set(a[j],[]);groups.get(a[j]).push(a);}
   if(groups.size>1)best=Math.min(best,1+Math.max(...[...groups.values()].map(g=>rank(g,ix.filter(k=>k!==j)))));
  }return best;
 }
 const found={};
 for(let i=0;i+7<=G.length;i++)for(const [a,b] of [[3,3],[3,4],[4,3],[4,4]])for(const m of [3,6]){
  const g=G.slice(i,i+a+b-1),A=rows(g.slice(0,a),m),B=rows(g.slice(a-1),m);
  if(!A.length||!B.length||A.length*B.length>800)continue;
  const C=[];
  for(const x of A)for(const y of B)if(x.at(-1)===y[0])C.push([...x,...y.slice(1)]);
  const ports=[...new Set(C.map(x=>x[a-1]))];if(ports.length<2||C.length>150)continue;
  const ix=g.map((_,j)=>j), MAX=Math.max(...ports.map(p=>rank(A.filter(x=>x.at(-1)===p),ix.slice(0,a-1))+rank(B.filter(x=>x[0]===p),B[0].map((_,j)=>j).slice(1))));
  if(MAX<1)continue;
  const total=rank(C,ix),diff=total-MAX;
  if(!(diff in found))found[diff]={P:P.slice(i,i+a+b),a,b,m,ports,MAX,total,lists:[A.length,B.length,C.length],C};
  if(Object.keys(found).length===2)return found;
 }
 return found;
}
const D=search();
if(String(D[0].P)!=="271,277,281,283,293,307,311"||D[0].total!==1||
   String(D[1].P)!=="89,97,101,103,107,109,113,127"||D[1].total!==2||
   D[0].MAX!==1||D[1].MAX!==1)throw Error("certificate");
```
