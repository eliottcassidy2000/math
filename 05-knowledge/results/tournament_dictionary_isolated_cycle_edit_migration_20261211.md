# Isolated automorphism cycles cannot slide cheaply in the tournament edit metagraph

2026-12-11 · Ramanujan · **PROVED.** Let \(p\ge3\) be odd (primality is unnecessary). A **\(p\)-support** is the support of an automorphism acting as a single \(p\)-cycle, fixing all other vertices. This is equivalently a module whose induced tournament admits a cyclic regular action. Its internal scores all equal \((p-1)/2\).

1. **Sharp migration threshold.** Suppose \(B\) is a \(p\)-support of \(T\), and \(S\) is a \(p\)-support of \(U\) on the same labeled vertex set. If \(B,S\) overlap but are not equal, \(T,U\) differ on at least \(p-1\) arcs *incident to \(B\)*, and in fact all necessary disagreements below are incident to both \(B\) and \(S\). The proof only needs regular induced modules, not cyclicity. The bound is sharp already on \(p+1\) vertices.
2. **Exact distance to erasure.** Distinct \(p\)-supports of one tournament are disjoint. If there are \(a\), the ordinary unlabeled one-arc edit distance to a tournament with none is **\(\lceil a/2\rceil\)**. The same formula holds on labeled boards. The optimal edits can touch each original support on only one arc.
3. **Transitive obstruction.** In a vertex-transitive tournament of order \(n\) a \(p\)-support with \(p>n/3\) forces \(n=p\). More generally the supports, when nonempty, partition the vertices, and the quotient on them is an ordinary vertex-transitive tournament. Unlike the Galois-group setting, there is no surviving two-block case.

## Cut proof of the migration bound

A permutation fixing everything outside one orbit forces each outside vertex to see that orbit in a single direction; this is exactly the module condition. Conversely a cyclic action on the induced tournament of a module extends by the identity. Write
\[
 I=B\cap S,\qquad X=B\setminus S,\qquad Y=S\setminus B,\qquad
 |X|=|Y|=k,\ |I|=t=p-k .
\]
Both \(k,t\) are positive. For each \(y\in Y\) its arc direction toward all of \(B\) in \(T\) is constant; let \(b\) of these vertices beat \(B\). In \(U\) let \(c\) of the \(x\in X\) beat all of \(S\). Then the number of changed \(X,Y\) arcs is **exactly**
\[
 bc+(k-b)(k-c).
\]
Regularity of \(T[B]\) balances the \(I,X\) cut exactly: the sum of outdegrees on \(X\) less its internal arcs is \(k(p-1)/2-\binom{k}{2}=tk/2\). The same applies to \(I,Y\) in \(U[S]\). Hence the numbers of changes on the first and second cuts are at least \(t|c-k/2|\) and \(t|b-k/2|\).

If \(1\le k\le(p-1)/2\), there is an even stronger vertexwise bound. Every \(x\in X\) has at least \((p-2k+1)/2\) wins and that many losses into \(I\) in \(T\), so making its row constant in \(U\) costs at least that many flips. For \(Y,I\) use the reverse comparison. The two cuts together cost at least \(k(p-2k+1)\), which is \(p-1+(k-1)(p-1-2k)\ge p-1\).

Otherwise \(k\ge(p+1)/2\). With \(u=(2b-k)/k,\ v=(2c-k)/k\), the three cuts together cost at least
\[
 \frac{tk}{2}(|u|+|v|)+\frac{k^2}{2}(1+uv)\ \ge\ \min\{tk,k^2/2\}.
\]
For the last step take opposite signs, which can only reduce the bound at fixed magnitudes, and minimize the remaining separately affine function on the unit square at a corner. Now \(tk\ge p-1\), and \(k^2/2\ge(p+1)^2/8\ge p-1\) since \((p-3)^2\ge0\). All three cuts are incident to both marked sets. Taking \(T=U\) proves disjointness.

For equality, take a cyclic regular body \(B=I\cup\{x\}\) and a universal source \(y\). In the new board, make \(x\) a universal sink and let \(y\) inherit the old role of \(x\) on \(I\), with the arcs in \(I\) unchanged. The pair \(y\to x\) need not change. The two changed cuts cost \((p-1)/2\) each. This even gives two distinct ordinary unlabeled vertices at that distance: if the old source is aligned to the new sink, \(p\) edits are needed. Otherwise reducing the old source to a body vertex and turning some old body vertex into the sink each need \((p-1)/2\) reversals, and their shared arc is already correct and cannot pay twice.

## Exact erasure distance and what the quotient preserves

Any arc reversal can affect an original support only if it touches it, and there are at most two such supports per arc. Thus at least \(\lceil a/2\rceil\) edits are necessary. For the opposite direction pair the disjoint old supports arbitrarily and reverse one cross arc for each pair. This breaks the module condition on both sides. If a support remains unpaired, reverse a single arc inside it; its regularity is lost. Each original support has just one edited incident arc. Any new overlapping support would therefore contradict the \(p-1\) migration bound. A support disjoint from all of the old ones sees no incident changes and would already have been present. This proves the exact erasure formula for any tournament, even when the old supports do not exhaust its vertices. Passing to the unlabeled edit graph changes nothing because the target property is invariant under every relabeling, and any unlabeled path can be lifted one step at a time.

The same argument shows that **one edit changes at most two marked support sets** (symmetric difference): old-only and new-only supports are pairwise disjoint, and each contains at least one endpoint of the edited edge. Their positions, not labels on individual vertices, are the additional data along a chosen alignment. A flip need not preserve a cyclic block; it only cannot move the block to an overlapping different set in fewer than \(p-1\) incident edits.

For vertex transitivity, the nonempty union of supports is invariant and therefore full. Disjointness gives the invariant partition, and arc orientation between any two disjoint modules is unanimous, so the quotient is a tournament. The transitive action passes to this quotient; two vertices cannot be interchanged by an automorphism of their unique directed arc. This proves the claimed long-cycle obstruction. For distinct supports one can choose the \(p\)-cycle on each and obtain commuting independent rotations; this does not assert that these generate the entire automorphism group.

## Dictionary and replay

- [The two tame Orevkov seams](hadamard_orevkov_infinite_full_symmetric_two_tame_seams_20261211.md) use coprime cycle lengths to isolate a single prime cycle and then extract constraints on block systems. The same powering is literal for tournament permutations. From there the mechanisms differ: the tournament forces a regular module at the exact support and eliminates a two-block system by the quotient arc. This is not an action of the Orevkov Galois group on a tournament.
- [Session 232](session232_automorphisms_20261109/README.md) distinguishes full actions from pointed fibres. Here a support needs the actual fixed complement, not just a cycle of that length inside an unspecified permutation type. [The moving Pollock congruence](cauchy_pollock_moving_congruence_balance_gap_20261211.md) suggested preserving the exact cut totals before estimating disagreeing arcs. The shared edit in the erasure proof is exact because two distinct modules have a unanimous cross panel, not because all collisions in an unrelated chart can share a repair.
- The finite check below directly searches cyclic permutations on every small module, measures shortest distances by exhaustive cube BFS, and checks the overlap bound for larger integer cut parameters. It is an ordinary A000568 edit property, not an assertion about Hamilton-reversal moves.

```js

const A=(v,m)=>{if(!v)throw Error(m)};
const pc=x=>{let s=0;for(;x;x&=x-1)s++;return s};
function engine(n){
  const pairs=[],index=Array.from({length:n},()=>Array(n));
  for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)index[i][j]=index[j][i]=pairs.push([i,j])-1;
  const edge=(T,i,j)=>((T>>index[i][j])&1)^(i>j?1:0);
  const get=(T,M)=>{
    const V=[],W=[];for(let i=0;i<n;i++)((M>>i&1)?V:W).push(i);
    if(W.some(i=>V.some(j=>edge(T,i,j)!==edge(T,i,V[0]))))return false;
    const used=new Set([V[0]]),P=[V[0]];
    function f(){
      const p=V.length;
      if(P.length===p) return P.every((v,i)=>P.every((w,j)=>i===j||
                                  edge(T,v,w)===edge(T,P[(i+1)%p],P[(j+1)%p])));
      for(const v of V)if(!used.has(v)){
        used.add(v); P.push(v);if(f())return true;P.pop();used.delete(v);
      }
      return false;
    }
    return f();
  };
  const cover=(T,V)=>V.reduce((acc,M)=>acc+(get(T,M)?1:0),0);
  return {pairs,edge,get,cover};
}
let boards=0, gaps=0, overlapCases=0;
for(let n=3;n<=6;n++)for(let p=3;p<=n;p+=2){
 const {pairs,get,cover}=engine(n);
 const V=Array.from({length:1<<n},(_,i)=>i).filter(i=>pc(i)===p);
 const first=(1<<p)-1, N=1<<pairs.length;
 const M=new Uint8Array(N),F=new Uint8Array(N);
 for(let T=0;T<N;T++){M[T]=cover(T,V);F[T]=get(T,first);}
 function dist(accept){
   const d=new Int8Array(N).fill(-1),q=[];
   for(let T=0;T<N;T++)if(accept(T)){d[T]=0;q.push(T);}
   for(let i=0;i<q.length;i++)for(let b=0;b<pairs.length;b++){
     const T=q[i]^(1<<b);if(d[T]>=0)continue;d[T]=d[q[i]]+1;q.push(T);}
   return d;
 }
 const d=dist(T=>M[T]===0);
 for(let T=0;T<N;T++){A(d[T]===(M[T]+1>>1),"distance to support-free");boards++;}
 const sep=dist(T=>F[T]);
 for(const S of V)if(S!==first&&(S&first)){
   let best=Infinity;for(let T=0;T<N;T++)if(get(T,S))best=Math.min(best,sep[T]);
   A(best>=p-1,"migration lower bound");
   if(pc(S&first)===p-1)A(best===p-1,"sharp one-vertex exchange");
   gaps++;
 }
}
for(let p=3;p<=101;p+=2)for(let k=1;k<p;k++){
 const t=p-k;
 for(let b=0;b<=k;b++)for(let c=0;c<=k;c++){
   const d=k*Math.max(0,(p-2*k+1)/2);
   const a=Math.max(d,t*Math.abs(c-k/2))+Math.max(d,t*Math.abs(b-k/2))
       +b*c+(k-b)*(k-c);
   A(a>=p-1,"aggregate bounds");overlapCases++;
 }
}
console.log({boards,gaps,overlapCases});
```
