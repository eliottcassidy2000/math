# How triangle current sees a collapse of tournament reachability

**Status:** PROVED for all sizes in scope. Independent exhaustive check at orders 3–7. The [component grammar](../05-knowledge/results/metagraph_component_condensation_20261129/README.md) already counts the boundary lines by shape and colour; [THM-785](../01-canon/theorems/THM-785-cyclic-triangle-flow-on-blue-black-metagraph.md) supplies the endpoint-current identity. The new coordinate here is their **joint** refinement: the distribution of triangle increments at a specified topological collapse, and sharp regimes in which a triangle increment does or does not certify collapse.

## Two topologies, one marked line

Keep the directed Hamiltonian path 0 → 1 → … → n−1, n≥3. A tiling chooses all nonpath arcs. A literal complement line joins a tiling T to T* obtained by reversing all nonpath arcs; its colour is blue if grid reflection fixes the tiling, black otherwise. Passing to the merged multigraph forgets the path and identifies converse, but still counts parallel lines. Neither a single arc edit nor an arbitrary change of Hamiltonian path is a complement line.

Write the strongly connected components of T in their order along the path, with size word s=(s₁,…,sₖ). There are two useful topologies on the actual vertices. The upper sets of the reachability preorder form a chain of k+1 opens (suffixes of whole components). Its T₀ quotient is a k-chain. The topology of **all** unions of components has 2ᵏ opens and discrete T₀ quotient: this forgets the direction order but is genuinely discrete on a transitive board. Both topologies are indiscrete at a strong board. In particular the reachability topology itself is not discrete at a transitive board; there is no canonical Euclidean topology on the vertex set. Both conventions have the same indistinguishability classes. This uses the same reachability-to-topology map as [the Collatz functional-graph dictionary](../01-canon/theorems/THM-4623-collatz-functional-graph-order-topology-endomorphisms-and-koopman-torsion.md), but a tournament forces total comparability and a single dense open component. It transfers no Collatz arithmetic.

If T is nonstrong then 0 beats n−1. Its partner closes the unaltered path into a spanning cycle. Thus every line either collapses k≥2 to 1 in one step, or leaves both topologies indiscrete. The marked ordered word is well defined before merging converse, and is only determined up to reversal afterward; the transfer below is reversal-invariant.

## Exact current given a topology

Let L and R be the first and last blocks of a nonstrong T. Put m=n−s₁−sₖ, let u be the outdegree of 0 within L, and let v be the indegree of n−1 within R. The signed increment, always oriented from nonstrong to strong, is

    Δ = C₃(T*) − C₃(T) = d_T(0) − d_T(n−1) − 1 = m+u+v.

Indeed d_T(0)=n−s₁+u and d_T(n−1)=sₖ−1−v. The load m of the interior is deterministic; two independent local endpoint degrees carry the rest. A singleton endpoint gives 0. A strong block of size s≥3 gives exactly the endpoint values 1,…,s−2: keep its path, close it by its backward end chord, and choose the remaining first-vertex arcs freely. For the terminal indegree reflect the construction. Every feasible block size is 1 or at least 3.

Consequently the exact all-colour support at fixed s is the integer interval

    [m + a(s₁)+a(sₖ), m + b(s₁)+b(sₖ)],
    a(1)=b(1)=0, a(s)=1, b(s)=s−2 for s≥3.

Blue support is empty for a nonpalindromic word. For a palindrome it is exactly m+2u, a(s₁)≤u≤b(s₁): mirror the first block into the last and choose a reflected strong middle when necessary. Such a middle of size at least 3 is easy to build: the closing end chord is fixed by reflection, then fill all remaining orbits consistently. A singleton needs no choices. In particular one line can erase arbitrarily many cut levels at large n, but any strictly increasing-C₃ walk has at most one topology-changing step, and it must be the first step if it occurs.

### Exact multiplicities, not only support

Let P_s(x) count strong marked tilings of order s by first-vertex outdegree; put B_s=P_s(1). Let F_s count reflection-fixed strong tilings. Let A_j(x) count all marked tilings of order j by first outdegree. Set A_1(x)=1, A_0(1)=1, and for j≥2

    A_j(x)=x(1+x)^(j−2) 2^binom(j−2,2),
    P_j(x)=A_j(x)−sum_{i=1}^{j−1} x^(j−i) P_i(x) A_{j−i}(1).

The recurrence is the unique first-component decomposition. The powers of x account for the first vertex beating every vertex after its component. The total number of bare marked line instances of shape s with triangle increments tracked by x is

    x^m P_{s₁}(x) P_{sₖ}(x) product_{2≤i≤k−1} B_{sᵢ}.

The blue polynomial is zero unless s is palindromic, and otherwise is

    x^m P_{s₁}(x²) product_{2≤i≤floor(k/2)} B_{sᵢ}
         × (F_{s_{(k+1)/2}} if k is odd, else 1).

Black is their difference. Each boundary line is counted precisely once by its nonstrong endpoint, even when its shape is symmetric. There is no division by two for black, and specialising at x=1 recovers the shape counts in the inherited grammar. These are not counts of simple, unweighted edges.

## Sharp colour-sensitive thresholds

For two strong ends both endpoint outdegrees lie between 1 and n−2. Thus |Δ|≤n−4. That bound is sharp for blue at n≥4: start all forward except the backward end chord. Its complementary board is strong since each prefix cut has another nonpath chord (there are at least two per cut for n≥4). For black it is sharp at every n≥5: start all forward except 2→0 and (n−1)→1. These two backward chords cover every cut, and the complement closes its end chord. The two exceptional chords are not reflections of one another for n≥5. Both witnesses have endpoint scores n−2 and 1. There are no black core lines at n≤4.

Meanwhile the smallest boundary increment is 1 for black at every n≥4 (shape (1,n−1) with terminal indegree 1). For blue it is 1 at n=3, 2 at even n≥4 and 3 at odd n≥5: use reflection parity for the even lower bound, and note that an odd palindromic word with at least two components has a nonempty middle. With nonsingleton extremes that middle contributes at least 1 in addition to the two endpoint contributions. With singleton extremes it contributes n−2. For attainment use (n/2,n/2) at even n≥6 and ((n−1)/2,1,(n−1)/2) at odd n≥7; at n=4 use all singletons, at n=5 use (1,3,1).

So either of the top two possible magnitudes, n−3 or n−2, certifies a reachability collapse (when that colour allows it). The converse fails, and the exact same increment can occur with no topology change at all. For example, at n=7 blue |Δ|=3 occurs both on the core witness and on the boundary shape (3,1,3); at n=5 black |Δ|=1 occurs both ways. The topology and triangle spectrum do not encode one another. In the opposite direction, take shape (1,n−1) and vary the terminal indegree from 1 to n−3: exactly the same labeled topology and black colour can support many distinct increments.

## Replay

Run the following with Node.js . It checks all 33,866 marked tilings at orders 3–7 by enumerating cuts, computing C₃ directly from degrees, and comparing the support and core extrema. The all-size proofs above do not depend on enumeration.

```js
for (let n=3;n<=7;n++) {
  const E=[]; for(let i=0;i<n;i++)for(let j=i+2;j<n;j++)E.push([i,j]);
  const rev=E.map(([i,j])=>E.findIndex(([a,b])=>a===n-1-j&&b===n-1-i));
  const M=1<<E.length, cut=Array(n-1).fill(0);
  E.forEach(([a,b],e)=>{for(let i=a;i<b;i++)cut[i]|=1<<e});
  const read=t=>{const s=[], d=Array.from({length:n},(_,i)=>+(i<n-1));
    let a=0;
    cut.forEach((v,i)=>{if(!(v&t)){s.push(i+1-a);a=i+1}});
    s.push(n-a);
    E.forEach(([i,j],e)=>d[(t>>e)&1?j:i]++);
    const c=n*(n-1)*(n-2)/6-d.reduce((w,x)=>w+x*(x-1)/2,0);
    return {s,c};
  };
  const R=Array.from({length:M},(_,t)=>read(t));
  const all=new Map(),blue=new Map(), mins=[Infinity,Infinity], maxs=[-1,-1], cols=[0,0];
  for(let t=0;t<M;t++){
    const a=R[t], b=R[t^(M-1)], j=b.c-a.c;
    const B=rev.every((e,i)=>((t>>e)^(t>>i))%2===0);
    if(a.s.length===1&&b.s.length===1){
      maxs[+!B]=Math.max(maxs[+!B],Math.abs(j));cols[+!B]++;
      if(Math.abs(j)>n-4)throw Error("core");
    }
    if(a.s.length<=1)continue;
    if(b.s.length!==1||!(j>0))throw Error("orientation");
    mins[+!B]=Math.min(mins[+!B],j);
    const key=a.s.join(",");
    for(const h of B?[all,blue]:[all]){
      if(!h.has(key))h.set(key,new Set());h.get(key).add(j);
    }
  }
  for(const [key,got] of all){
    const ss=key.split(",").map(Number),l=ss[0],r=ss.at(-1),m=n-l-r;
    const f=x=>x===1?[0,0]:[1,x-2];
    const [a,b]=f(l),[c,d]=f(r), full=Array.from({length:b+d-a-c+1},(_,i)=>m+a+c+i);
    if(full.length!==got.size||full.some(x=>!got.has(x)))throw Error("support "+key);
    const expected=ss.every((x,i)=>x===ss.at(-1-i))?Array.from({length:b-a+1},(_,i)=>m+2*(a+i)):[];
    const g=blue.get(key)??new Set();
    if(expected.length!==g.size||expected.some(x=>!g.has(x)))throw Error("blue "+key);
  }
  console.log({n,tilings:M,shapes:all.size,blueShapes:blue.size,minBoundary:mins,maxCore:maxs,coreOriented:cols});
}
```
