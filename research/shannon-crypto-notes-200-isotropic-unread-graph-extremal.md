# Exact extremal unread graph for the tournament quadratic carry

Circular pass 29/223. [Source 200](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000200-adaptive-coin-flipping-bound). Read intro and its sequential-versus-fixed distinction; this is an independent finite observation problem, not a strategy for corrupting a protocol. The previous pass prices the smallest graph with nonzero quadratic variation; now we price the largest graph with no internal quadratic variation, giving a lower bound for EVERY adaptive exact read tree.

Let F be a simple graph on n named vertices, m edges, c components. Its binary cycle space W carries B(v,w)=v·w+ℓ(v)ℓ(w), all-edge parity ℓ. Call F isotropic when B vanishes on W×W.

## Theorem
For n≥5, the maximum possible number of edges of an isotropic F is exactly 2n−3. At n4 it is 6, and n3 it is 3.

Proof. In the m-dimensional edge space the polar form I+J has rank m when m even and m−1 when m odd. Any isotropic subspace therefore has dimension ≤ceil(m/2) (mod out the radical and use symplectic dimension). A connected graph has dim W=m−n+1, so m≤2n−1. If m=2n−2 or 2n−1, W is maximal-dimensional isotropic, hence W=W^⊥_B, including the radical if present. Every even-weight cut belongs to W^⊥_B, because it is dot-orthogonal to W and has ℓ=0. Therefore EVERY even-weight cut is a cycle.

A vertex of even positive degree would have its star cut in W; but each of its neighbors has degree one in that star, contradiction. Hence all vertices have odd degree. For any u,v the sum of their two star cuts is even-weight, so its incidence boundary vanishes. Thus all columns of the graph Laplacian modulo 2 are identical. Since all diagonal entries are one, every entry is one, and F is complete. Its edge count is 2n−2 only at n4 (ignoring n1); it cannot equal 2n−1 at any n≥5. This proves the connected upper bound. In disconnected graphs with c≥2, apply the connected bound to each nontrivial component, including n2,3,4 separately: each has at most 2v−2 edges (the isolated case has zero). Thus m≤2n−2c≤2n−4.

Attainment: the book K_{2,n−2} plus its one hub edge has 2n−3 edges. Its cycle space has a basis of n−2 triangles, one per page. Distinct triangles share just the hub edge, so dot=1 and parity product=1, meaning B=0; this proves isotropy. Exact enumeration n3…6 yields optimal edge counts (3,6,7,9) with numbers of attaining labeled graphs (1,1,30,15).

## Consequence for adaptive observations
Consider any exact deterministic adaptive arc-read tree that computes Q+h (h affine) on a fixed vertex-score-parity fiber of K_n. At a leaf, the unqueried edge set F permits arbitrary translation by its cycle space. If B is nonzero there, the quadratic remains nonconstant, contrary to an exact answer. Thus F isotropic and leaf read cost at least E−(2n−3)=(n−2)(n−3)/2. A fixed complete cycle-coordinate bank of E−n+1 reads is always sufficient (unread tree edges are reconstructed uniquely). The universal gap between lower and upper bounds is only n−2 reads. This contrasts with arbitrary linear projections: the rank of the quadratic alone gives only a roughly n²/4 lower bound, whereas geometry requires roughly n²/2 named reads.

At n5 the lower bound 3 is not attainable as an exact tree for EVERY transcript. In fact worst depth exactly 5 for ALL 64 affine linear corrections on the zero-boundary fiber (and hence every translated fiber, since translation changes only affine terms). Exact DP over subsets of the 64 possible states: if output constant set depth0, else minimize 1+max(depth of two nonempty children) over arc tests. Use all triangle basis coordinates to enumerate, as follows.
```js
const n=5,e=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)e.push([i,j]);
const E=e.length,states=[];for(let x=0;x<1<<E;x++){let d=0,q=0;for(let i=0;i<E;i++)if(x>>i&1){d^=(1<<e[i][0])|(1<<e[i][1]);for(let j=0;j<i;j++)if(x>>j&1&&e[i].every(v=>!e[j].includes(v)))q^=1}if(!d)states.push([x,q])}
const masks=e.map((_,j)=>states.reduce((s,[x],i)=>s|(BigInt((x>>j)&1)<<BigInt(i)),0n));const all=(1n<<BigInt(states.length))-1n;const hist={};
const pc=x=>{let p=0;while(x){x&=x-1;p^=1}return p};
for(let h=0;h<64;h++){const ix=e.map(([i,j],k)=>i!==0?k:-1).filter(k=>k>=0);const hm=ix.reduce((a,k,j)=>a|((h>>j&1)<<k),0);
const out=states.reduce((s,[x,q],i)=>s|(BigInt(q^pc(x&hm))<<BigInt(i)),0n);
const memo=new Map();function dp(s){if(!(s&out)||!(s&(all^out)))return 0;if(memo.has(s))return memo.get(s);let b=E;for(let m of masks){const a=s&m,z=s^a;if(a&&z)b=Math.min(b,1+Math.max(dp(a),dp(z)))}memo.set(s,b);return b}const d=dp(all);hist[d]=(hist[d]??0)+1;}console.log(hist); // {5:64}
```

Archive roots:
- [berggren-rank-one-parity-wait-overlap.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/berggren-rank-one-parity-wait-overlap.md)
- [alternating-half-gap-exact-burst-tariffs.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/alternating-half-gap-exact-burst-tariffs.md)
- [backward-max-plus-observation-quotas.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/backward-max-plus-observation-quotas.md)
Berggren overlap: two parent intervals may overlap but their shared charge needs explicit handling; the book shares one edge between every pair of cycle witnesses, making the mixed pairing vanish. Half-gap burst tariff: grouping several errors changes the budget compared to charging sites independently; a graph cycle span is the correct grouping. Backward max-plus quotas: the leaf constraint can identify all unsafe unresolved directions jointly instead of inspecting each potential bit. Complements the peer's [adaptive named parity geometry](https://github.com/eliottcassidy2000/math/commit/6682446db22d943c24e1c033ff0e76702a04f892): one parity sees a missing triple moment, here every exact read tree is forced to leave an isotropic graph.
