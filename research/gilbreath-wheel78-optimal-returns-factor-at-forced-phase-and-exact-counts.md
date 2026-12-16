# Every optimal 78-wheel return hits phase 1 on every turn

2026-12-16. For the normalized 5·7·11·13 wheel of size M=5005 and step alphabet {1,2,13}, use the [all-turn frontier](https://github.com/eliottcassidy2000/math/blob/7ec70169744cdb6fdd71c75f9937d352a47ba8fd/research/gilbreath-wheel78-all-turns-exact-pareto-frontier.md) and [same-phase marked one-turn ledger](https://github.com/eliottcassidy2000/math/blob/bee78f684c2f901f9f4372eb268f578345fc9118/research/gilbreath-wheel78-marked-one-turn-exact-gap-price-frontier.md). The frontier alone does not tell us whether an optimum can skip the phase seam or how many physical words attain it. Both questions have exact answers.

## The equality graph has a forced one-turn port

For the costs l, l+6k and l+7k, respectively, keep only arcs tight against the potential from the all-turn proof. This is valid for arbitrarily many turns: on a closed walk that attains one of the supporting lines, the nonnegative arc slacks must all vanish. Conversely a closed walk on tight arcs has equality. In each of these three graphs deleting normalized vertex 1 makes the graph acyclic. Furthermore each first-return path from vertex 1 to itself on tight arcs has total displacement **exactly 5005**, not merely a positive multiple. The replay checks both claims: topological elimination exhausts all 5,004 other vertices, and the minimum and maximum total displacement in that acyclic lift are both 5,005. These are local graph checks, not scans of up to a fixed number of turns.

Consequently a T-turn Pareto-optimal marked return splits into T one-turn optimal words at phase 1. In fact any unmarked cycle on either lower supporting face visits phase 1, and those visits are exactly one turn apart. At the kink both supporting costs may be used. This is stronger than constructing some optima by concatenation: no optimum on the exposed frontier can skip the port.

## Exact word-count polynomials

Let B₆(z), B₇(z) be the generating functions by number k of long gaps over one-turn tight words rooted at phase 1, with the **first raw gap marked 6**. Their supports are 316,…,352 and 314,…,316, respectively. Let A_b be the corresponding polynomial when the first gap is not prescribed. Exact integer tabulation gives
     
    A₆(z)=4B₆(z),     A₇(z)=4B₇(z).
     
Therefore the number of T-turn optimal words with k long gaps after the original single first-gap mark is exactly
    
    [z^k] B_b(z) A_b(z)^(T−1) = 4^(T−1) [z^k] B_b(z)^T,
    
choosing the face whose k/T interval contains the target. At k=316T the two formulas agree. If one deliberately repeats the first-gap mark on every turn, the 4^(T−1) factor is omitted. Even the fastest endpoint has over 10^66 marked physical words per turn; its exact coefficient at 352 is
     
    2^127 · 3^8 · 5^8 · 7^4 · 31^2 · 59^2 · 89^2 · 151 · 683.
     
This counts words in the finite wheel, not entropy of actual prime gaps. The **forced port** coexists with extremely large path multiplicity.

### Exact replay

```js
const M=5005,E=[],ok=x=>[5,7,11,13].every(p=>x%p);
for(let u=0;u<M;u++)if(ok(u))for(const s of [1,2,13])if(ok((u+s)%M))
 E.push([u,(u+s)%M,s,+(s===13)]);
function face(b,c) {
 const w=(s,k)=>M*(1+b*k)-c*s,H=new Int32Array(M);
 for(let pass=0;pass<2;pass++)for(const [u,v,s,k] of E)
   H[v]=Math.min(H[v],H[u]+w(s,k));
 const F=Array.from({length:M},()=>[]),deg=new Uint16Array(M);
 for(const [u,v,s,k] of E){
  if(H[v]>H[u]+w(s,k))throw Error("potential");
  if(H[v]===H[u]+w(s,k)){F[u].push([v,s,k]);if(u!==1&&v!==1)deg[v]++;}
 }
 const Q=[];for(let x=0;x<M;x++)if(x!==1&&!deg[x])Q.push(x);
 const V=new Int32Array(M).fill(-1),U=new Int32Array(M).fill(999999);
 let lo=999999,hi=-1;
 for(const [v,s] of F[1]){V[v]=Math.max(V[v],s);U[v]=Math.min(U[v],s);}
 for(let j=0;j<Q.length;j++) {
  const u=Q[j];for(const [v,s] of F[u]){
   if(v===1){if(V[u]>=0){hi=Math.max(hi,V[u]+s);lo=Math.min(lo,U[u]+s);}}
   else{
    if(V[u]>=0){V[v]=Math.max(V[v],V[u]+s);U[v]=Math.min(U[v],U[u]+s);}
    if(!--deg[v])Q.push(v);
   }
  }
 }
 if(Q.length!==M-1||lo!==M||hi!==M)throw Error("port");
 function one(marked){
  const D=Array.from({length:M+1},()=>new Map());
  for(const [,s,k] of F[1])if(!marked||s===1)D[s].set(k,1n);
  for(let j=1;j<M;j++)if(D[j].size)for(const [,s,k] of F[(1+j)%M])if(j+s<=M)
   for(const [l,n] of D[j])D[j+s].set(l+k,(D[j+s].get(l+k)??0n)+n);
  return D[M];
 }
 const A=one(false),B=one(true);
 if(A.size!==B.size||[...B].some(([k,n])=>A.get(k)!==4n*n))throw Error("ratio");
 return B;
}
const B0=face(0,618), B6=face(6,2730), B7=face(7,3046);
if([...B6.keys()].sort((a,b)=>a-b).join()!==
   Array.from({length:37},(_,j)=>316+j).join()||
   [...B7.keys()].sort().join()!=="314,315,316"||
   B6.get(316)!==B7.get(316))throw Error("support");
const C=2n**127n*3n**8n*5n**8n*7n**4n*31n**2n*59n**2n*89n**2n*151n*683n;
if(B0.size!==1||B6.get(352)!==C||B0.get(352)!==C)throw Error("count");
```

Cross-archive distinctions: the [two-port frontier proof](https://github.com/eliottcassidy2000/math/blob/c2452c7b944da67722c0980b9509b77243a2e8ee/research/gilbreath-wheel78-two-port-transfer-no-multiturn-discount.md) prices all returns but does not enumerate all equality paths; [winding residue lifts](https://github.com/eliottcassidy2000/absolute-shtuka/blob/e2f69cc4fffba1905256133e62e0851a9f163fdc/notes/marked-winding-general-graph-eventual-price-and-critical-residue-lifts.md) keep a physical vertex along with the reduced cost; the [dyadic reset phase replay](https://github.com/eliottcassidy2000/math/blob/26c486a112955a95e94fd8f05a7c5af74ae0f2d2/research/ramanujan-gilbreath-wheel78-dyadic-reset-and-final-gap-parity.md) keeps actual wall parity, which the word-count polynomial here does not track. The [actual-prime scanner](https://github.com/eliottcassidy2000/math/blob/b6a9d9d827a3495865da35e34a2278caf96055ce/research/gilbreath-14-gap-wheel-next-primes-and-256-cycle-admissibility-cutoff.md) measures a different alphabet and only finite consecutive data. No uniform prime estimate follows from the number of wheel words.
