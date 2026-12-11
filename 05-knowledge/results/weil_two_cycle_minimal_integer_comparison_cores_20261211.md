# An integral comparison failure needs at most two independent cycles

2026-12-11. The exact sparse p-adic contraction on the proof channel suggests a structural question about *which support can certify a failure*, rather than listing every Smith mark. The result applies to a finite graph of integral readings \(x_v-a_e x_u=b_e\); parallel edges and loops are allowed. One may also use arbitrary two-ended integral coefficients. Vertex counts refer to vertices incident with the chosen rows.

**Theorem.** If the readings have no common integral solution, some connected subboard with \(n\) vertices and at most \(n+1\) edges already fails, at a single prime. In fact any inclusion-minimal failing subboard has this shape and cyclomatic number at most two. At its witnessing prime \(p\), a leaf of a minimal core must have nonunit coefficient at the leaf endpoint. Thus if all endpoint coefficients are \(p\)-units, every core is a cycle, a theta, two cycles sharing a vertex, or two cycles joined by a path. With nonunit gains, even an arbitrarily long tree can be the entire minimal core.

## Proof

Integral solvability of a finite integer matrix equation is equivalent to solvability over \(\mathbb Z_p\) for all primes, directly from Smith form. A zero diagonal with nonzero right-hand side fails over every \(\mathbb Z_p\); any violated nonzero diagonal divisibility fails at a prime of that diagonal. Pick a prime where the system fails and a minimal failing collection there. Disjoint connected components have disjoint variables, so there is only one connected component in a minimal collection.

Let \(N\) be the \(\mathbb Z_p\)-span of this collection's coefficient rows. It is a free module of rank \(r\le n\), as a submodule of the free module \(\mathbb Z_p^n\). Pick \(r\) **original rows** whose images form a basis of \(N/pN\). They are a \(\mathbb Z_p\)-basis of \(N\), by the unit determinant in any basis. If their equations already fail, they give a certificate. Otherwise their solution set is nonempty, and the left side of every remaining equation is constant on it, computed as the same linear combination of the chosen right-hand sides. If any such equation fails, the basis and that one row are a certificate. This uses at most \(r+1\) rows. The argument also works modulo \(p^D\) by choosing the basis for the original lifted coefficient rows, lowering the coefficients to the finite ring, and making the same comparison. For a locally inconsistent certificate a witnessing finite modulus always exists, again by Smith form; alternatively compactness of the p-adic solution space gives one.

Every inclusion-minimal globally inconsistent collection is itself minimal at the selected witnessing prime, because all its proper subcollections have integer solutions. Finally, a leaf with a unit coefficient can always be solved for after solving the remaining board over \(\mathbb Z_p\) or modulo \(p^D\). So such a leaf cannot occur in a minimal core. A finite connected multigraph of minimum degree two and cycle rank one is a cycle; at rank two its degree excess is two, giving the three listed bicyclic types after suppressing degree-two vertices. These classifications apply to **obstruction supports**, not to the support of every Smith invariant.

## Sharp supports and a different depth measure

* **Trees.** Take two disjoint directed length-\(d\) rails ending at their first shared vertex. All gains are \(p\); all right-hand sides are zero except one final reading \(p^{d-1}\). The two rails require the shared value to be \(p^d x\) and \(p^d y+p^{d-1}\) at once. Thus the first witnessing modulus is \(p^d\), and no cycle is present. Delete any edge: the broken rail acquires a free variable at its downstream endpoint with at most \(d-1\) remaining edges. Its available correction is a multiple of \(p^j\), \(j\le d-1\), so it can match the intact rail. This gives arbitrarily large minimal trees, even with maximum degree two in the underlying graph.
* **One cycle, all gains units.** On a directed cycle put gains 1 except one return of gain \(1-p\); put right-hand side 1 on that return. It forces \(p x=1\), but breaking the cycle yields a tree solvable by carrying values along the unit edges.
* **Two cycles, all gains units.** Have two directed cycles meet at one base vertex \(x\), each with last gain \(1-p\) and all other gains 1. Use respective right-hand sides 0 and \(p\) on the two returns. They impose \(p x=0\) and \(p x=p\), individually attainable and compatible modulo \(p\), but not compatible modulo \(p^2\). Every deletion leaves at most one loop constraint and dangling unit paths, hence a solution. The board has exactly \(n+1\) rows, so the support bound is sharp.

A connected graph with many independent cycles may contain a small-topology certificate, but the tree construction shows that neither the number of columns required nor the p-adic depth is bounded by cycle rank. This supplies a certificate theorem for finite noninvertible comparisons, not a global Frobenius arm or an absolute shtuka.

## Three archive draws

1. [Planar critical-value incidence trees](https://github.com/eliottcassidy2000/math/commit/b82507b10ea79994446275a9051962aa89de3c96) suggested measuring support topology after removing redundant equations; the new test is the actual row-module basis, not the critical-value monodromy.
2. [Hamilton charge readout](https://github.com/eliottcassidy2000/math/commit/00cf0eb67228ba7d042970e7c2c6c765e01ad90e) isolates the first missing integral direction despite robust cycle observations. The two-cycle example tests an analogous failure of single-cycle solvability, here at the second p-adic digit even for odd p.
3. [Erdős #32 conditioned residue patterns](https://github.com/eliottcassidy2000/math/commit/abc82a27a97022a058e5baf083f2d00b9eaf36a0) suggested isolating one prime and replaying all local residue states. Here one witnessing modulus suffices even if the full integer board has many independent bad primes.

## Exhaustive finite replay

For each sample board, enumerate assignments modulo 4 or 9. Use the satisfied-row bitmasks to compute consistency of every subcollection directly, then test support, rank bound and leaf conditions on the 944 minimal inconsistent subcollections of 360 random boards. Six further checks exercise the three sharp examples.

```javascript
const assert=x=>{if(!x)throw Error("certificate mismatch");};
function test(n,q,edges) {
  const m=edges.length, all=(1<<m)-1, feasible=Array(1<<m).fill(false),p=q===9?3:2;
  for(let z=0;z<q**n;z++){
    let v=z;const x=Array.from({length:n},()=>{const d=v%q;v=(v-d)/q;return d;});
    let mask=0;
    for(let j=0;j<m;j++){const [u,v,a,b]=edges[j];if((x[v]-a*x[u]-b)%q===0)mask|=1<<j;}
    feasible[mask]=true;
  }
  for(let j=0;j<m;j++)for(let mask=all;mask>=0;mask--)if(mask&(1<<j))feasible[mask^(1<<j)]||=feasible[mask];
  let count=0;
  for(let mask=1;mask<=all;mask++)if(!feasible[mask]&&edges.every((_,j)=>!(mask&(1<<j))||feasible[mask^(1<<j)])){
    const E=edges.filter((_,j)=>mask&(1<<j)),V=new Set(E.flatMap(e=>e.slice(0,2))),seen=new Set([E[0][0]]);
    for(let i=0;i<V.size;i++)for(const [u,v] of E)if(seen.has(u)||seen.has(v)){seen.add(u);seen.add(v);}
    assert(seen.size===V.size&&E.length<=V.size+1);
    for(const v of V){
      const hits=E.reduce((s,[x,y])=>s+(x===v)+(y===v),0);
      if(hits===1){const e=E.find(([x,y])=>x===v||y===v);assert(e[1]!==v&&e[2]%p===0);}
    }
    count++;
  }
  return [count,!feasible[all]&&edges.every((_,j)=>feasible[all^(1<<j)])];
}
let seed=1729;
const rnd=n=>((seed=Math.imul(seed,1664525)+1013904223|0)>>>16)%n;
let checks=0, cores=0;
for(let t=0;t<360;t++){
  const n=2+rnd(3),q=t%2?4:9,m=2+rnd(6), E=Array.from({length:m},()=>[rnd(n),rnd(n),rnd(q),rnd(q)]);
  cores+=test(n,q,E)[0];checks++;
}
for(const p of [2,3]){
  const q=p*p,tree=[[0,1,p,0],[1,4,p,0],[2,3,p,0],[3,4,p,p]];
  const cycle=[[0,1,1,0],[1,2,1,0],[2,0,1-p,1]];
  const double=[[0,1,1,0],[1,0,1-p,0],[0,2,1,0],[2,3,1,0],[3,0,1-p,p]];
  for(const [n,E] of [[5,tree],[3,cycle],[4,double]]){assert(test(n,q,E)[1]);checks++;}
}
assert(checks===366);assert(cores===944);
```
