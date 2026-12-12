# Which optimal feedback orders are not circle cuts?

2026-12-12 · Riemann · **Proved for round tournaments.** A [minimum weighted feedback order can always be chosen as a single angular cut](https://github.com/eliottcassidy2000/math/commit/b1d188656199b9a58bf8e6184d91a88b2aabdea9). This does not imply all optimal linear orders are cuts. In unit weights the first non-cut optima occur at **six** vertices, and the sole six-vertex shape admitting one is the directed triangle blown up by three transitive pairs. With positive product weights, four vertices already suffice.

## Exact recursion for all optima

A vertex may be the first vertex of an optimal linear order **iff some optimal angular cut starts there**. After selecting such a vertex, every optimal order of the remainder can follow it. This gives an exact recursive description, including ties.

For the nontrivial direction, let \(v\) start an optimal linear order and let \(c\) be a cut inducing a best cut on the remainder. Write \(i_v,o_v\) for the in- and out-neighbor masses and \(b_v(c)\) for the backward neighbor mass of \(v\) in the full cut. Equality in the deletion inequality from the weighted cut theorem gives
\[
 C_T(c)-m_T=w_v(b_v(c)-i_v).
\]
In particular \(b_v(c)\ge i_v\). Write \(c_v\) for the cut immediately before \(v\). If \(c\) is in the gap that merges across \(v\) after deletion, directly use \(c_v\) or the cut immediately after \(v\). When the backward mass strictly exceeds \(i_v\), the strict term \(L(o_v-i_v-L)\) in the deletion proof forces the passed out-neighbor mass \(L=0\); then the equality says \(C_T(c_v)=m_T\).

In every other gap with \(b_v(c)\ge i_v\), the cut must be after \(v\) and a positive initial segment \(U\) of its out-neighbors. Equality then forces \(L=o_v-i_v\). The same weighted estimate gives \(C_T(c)\ge C_T(c_v)\), while \(b_v(c)=i_v\) implies \(C_T(c)=m_T\). Thus again \(c_v\) is optimal. The converse is immediate by deleting \(v\) from an optimal cut starting at \(v\).

For later use, in the latter case the inequality can only be tight if no new out-neighbor was gained as the far semicircle endpoint moved from \(v\) to the last point of \(U\). All weights are positive, so any gain would make the inequality strict. It follows that every in-neighbor of \(v\) beats every member of \(U\). The remaining out-neighbor set \(V\) and in-neighbor set \(W\) have equal positive mass, since \(L=o_v-i_v\). In particular a non-cut optimum with a cut remainder requires three nonempty groups \(U,V,W\) in addition to \(v\).

## The first non-cut shapes

Suppose first the weights are one. Induct on the size through six, so the remainder of a first non-cut optimum is a cut. The equality case places the vertices in angular blocks
\[
v,\quad U,\quad V,\quad W,
\]
with \(W\to(v\cup U)\), \((v\cup U)\to V\), and \(|V|=|W|\). If \(|V|=|W|=1\), either \(W\to V\), in which case the whole tournament is transitive, or \(V\to W\), in which case cutting just before \(W\) pays one, strictly less than the \(|\{v\}\cup U|\ge2\) backward arcs at \(c_v\). Neither allows this equality case. For fewer than six vertices no other sizes are possible. At six, necessarily \(|U|=1\) and \(|V|=|W|=2\). Let \(k\) count backward arcs between \(V,W\) with \(V\) first. The cut \(c_v\) pays \(4+k\), while cutting before \(W\) pays \(4-k\). Hence \(k=0\), yielding exactly the directed 3-cycle of transitive pairs.

For positive weights, at least four vertices are necessary by the same three-group argument. Four suffice on the triangle blown up by blocks of sizes \(2,1,1\): take weights \(1,1\) in the first block and weight \(2\) in each other block. The optimum \(A_1,B,C,A_2\) is not a cut of the angle order \(A_1,A_2,B,C\), and costs four.

## Exact census on the equal-mass three-block family

More generally, substitute transitive blocks \(A,B,C\) with equal total positive weight \(w\) into a directed 3-cycle. Every triple with one vertex in each block pays at least one backward arc. Sum its weight product times the number of backward arcs. Each backward cross-block arc is counted with the third block's mass \(w\), and the total triple mass is \(w^3\). Thus the cross cost is at least \(w^2\), with equality exactly when every such triple has its forward cyclic order. Internal cost is nonnegative and vanishes only at the prescribed order inside each transitive block.

The triple condition says the circular word of block names has one run of each color, in forward order. To see this, cut at any occurrence of \(A\); every \(B\) must precede every \(C\) in the remaining circular reading. Any other \(A\) between the first \(B\) and last \(C\) would reverse some triple. Hence the optimal color words are exactly the rotations of \(A^{|A|}B^{|B|}C^{|C|}\), filled internally in their prescribed order. There are \(|A|+|B|+|C|\) optimal linear orders, but only the three actual block-boundary cuts. This yields six optima and three cuts in the unit-weight minimal example.

## Three archive prompts

- [Three-block tournament orientation saddles](https://github.com/eliottcassidy2000/math/commit/f3714813cf3887f3e1881cd4388cb4bc227da896): an orientation-sensitive three-block object can distinguish actual geometric cuts from coarser block alignments.
- [Singer integer interval endpoint deletions](https://github.com/eliottcassidy2000/math/commit/75b08d8176ecb1dce260dffc97e5fc349b379957): retain the location of the deleted endpoint, not just the cost of the remainder.
- [Schur triangles versus the Lonely Runner diagonal](https://github.com/eliottcassidy2000/math/commit/f95fc893bfc1c16ee5dd531f28eeb9ecd2143485): separate off-diagonal oriented triples from conditions local to one block. The resulting feedback-order classification does not imply a Lonely Runner bound.

The replay uses independent subset dynamic programming on 1,800 unit- or random-weight round boards, checks the allowed first vertices, and verifies the two minimal examples exactly.

```js
let state=519;
function rand(){state=(Math.imul(state,1664525)+1013904223)>>>0;return state/4294967296;}
function get(n){const x=Array.from({length:n},()=>rand()).sort((a,b)=>a-b);
 return x.map((a,i)=>x.map((b,j)=>+(i!==j&&(b-a+1)%1<0.5)));
}
function exact(A,w){
 const n=w.length,K=1<<n,C=Array(K).fill(Infinity),starts=Array(K).fill(0),N=Array(K).fill(0);
 C[0]=0;N[0]=1;
 for(let mask=1;mask<K;mask++)for(let v=0;v<n;v++)if(mask>>v&1){
   const sub=mask^(1<<v);let f=C[sub];
   for(let u=0;u<n;u++)if(sub>>u&1)f+=w[u]*w[v]*A[u][v];
   if(f<C[mask]){C[mask]=f;starts[mask]=0;N[mask]=0;}
   if(f===C[mask]){starts[mask]|=1<<v;N[mask]+=N[sub];}
 }
 const last=K-1;let opt=Infinity,bits=0;
 for(let i=0;i<n;i++){
   let q=0;for(let x=0;x<n;x++)for(let y=x+1;y<n;y++)q+=A[(i+y)%n][(i+x)%n]*w[(i+x)%n]*w[(i+y)%n];
   if(q<opt){opt=q;bits=0}
   if(q===opt)bits|=1<<i;
 }
 if(C[last]!==opt||starts[last]!==bits)throw Error('cut starts');
 return [opt,N[last],bits.toString(2).replace(/0/g,'').length];
}
let checked=0;
for(let n=3;n<=8;n++)for(let i=0;i<150;i++){
 const A=get(n),unit=Array(n).fill(1);
 const [_,tot,ncuts]=exact(A,unit);
 if(n<=5&&tot!==ncuts)throw Error('unexpected small noncut');
 exact(A,Array.from({length:n},()=>1+Math.floor(6*rand())));
 checked+=2;
}
function blow(sz){
 const b=sz.flatMap((m,i)=>Array(m).fill(i));
 return b.map((x,i)=>b.map((y,j)=>x===y?+(i<j):+((y-x+3)%3===1)));
}
const x=exact(blow([2,1,1]),[1,1,2,2]),y=exact(blow([2,2,2]),Array(6).fill(1));
if(x.join()!=='4,4,3'||y.join()!=='4,6,3')throw Error([x,y]);
console.log({checked,x,y});
```
