# Exact one-rung and two-rung symmetry groups for a Chan–Pak family

[Chan and Pak, Conjecture 6.2](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17) asks whether Hamilton path counts of tournaments realize every odd integer except 7 and 21. The [rooted-size atlas](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/rooted-size-change) distinguishes observations from the labeled structures they summarize. Here is a concrete obstruction and repair in the language of automorphism towers: the one-rung response has a much bigger symmetry group than the tournament; the two-rung response reduces it to exactly the right group.

Let T be an ordinal sum of k directed triangles, with all arcs between successive blocks going forward. Let R_r(T) be the labeled function giving the exact Hamilton path count under every r-vertex attachment, with all old vertices named and all new arcs specified. Then
```
Aut(T)=C3^k,    Aut(R_1(T))=S3^k,    Aut(R_2(T))=C3^k.
```
In particular the orientations of the k directed triangles can be reversed independently without changing *any* one-vertex response. This yields exactly 2^k labeled tournaments with the same one-rung response and the same count 3^k. The two-rung function recovers all k signs. Already each one needs only a particular pair of singleton-contact probes.

## A directed positive representation of the continuation

Let M(i,j) count ordered path pairs partitioning all old vertices, with the first ending at i and the second starting at j. Write W_ij=M(i,j)+M(j,i). This is symmetric and positive because the real orientation i→j or j→i can be used in a compatible cover. More directly positivity of its identified cut coefficient follows from the [OCF path kernel](https://github.com/eliottcassidy2000/math/blob/982aa4ff7dd88790aaad96ab0bf1cd4edc1aa95c/05-knowledge/results/session230_creator_grammar_20261109/cut/PROOF.md). If the new vertex beats exactly X, then
```
H(T+v_X) = H(T) + Σ_(i in X, j not in X, i→j) W_ij.
```
For an old Hamilton path mark its vertices by x=1 on X. Legal insertions are at 0→1 transitions or an available endpoint. Their number is one plus the number of 1→0 transitions. The latter are counted by M(i,j) for arcs i→j leaving X, by joining both old path pieces. New paths for which deletion of v does not give an old Hamilton path have adjacent old pieces ending at j not in X and starting at i in X with the joining arc missing. Exactly then i→j, and the count is M(j,i). Add the two. This gives a cycle-cover representation supported on the actual old orientation, differing from the OCF kernel by a cut-invisible circulation. It is an alternate refinement of the [known quadratic extension grammar](https://github.com/eliottcassidy2000/math/blob/9fef90553e5c648af46adb87480d226adc2f9b4b/01-canon/theorems/THM-5266-the-extension-grammar-curried-one-vertex-extension-count-is-a-quadratic-form-the-additive-sub-grammar-never-outputs-7-or-21-extension-graph-and-toothpick-tree-to-order-9-first-creators-are-85-percent-with-degree-blind-genealogy.md), not a different Chan–Pak statement.

Thus the minimal labeled quadratic data are the base count, W, and weighted outdegree vector b_i=Σ_(i→j)W_ij. They can be read from the empty, singleton, and two-vertex out-neighborhoods. For two tournaments with the same table any differences in orientations form a balanced directed flow with weights W_ij along the original directions; a positive finite balanced flow decomposes into directed cycles. In particular no edge outside all directed cycles of the starting orientation can change in this observation fiber. This statement is necessary, not that every circulation reversal recomputes the same W.

## Exact tower law on triangle blocks

Neutral out-neighborhoods are exactly terminal unions of strongly connected components: the positive arc cut has zero precisely on those sets. Hence the entire one-rung table identifies each triangle block and its order. Within a block a 3-cycle rotation is transitive on vertices and on unordered pairs, and rotations in different blocks act independently. Therefore all the quadratic data are constant inside the corresponding vertex and pair orbits. Replacing the cyclic rotations by arbitrary permutations inside each 3-block does not change the one-rung table. This proves the exact one-rung group and exact fiber size.

To test the sign of one named block, keep both new vertices in that block's place in the ordinal order. In its three labels 0,1,2, let v beat only 0 and let w beat only 1 among those old labels; let v beat w. For old arcs 1→0→2→1 the count in the resulting five-vertex block is 13. For the opposite orientation it is 11. The direct subset DP below checks both values. Every other block contributes its common factor 3, giving 13·3^(k−1) versus 11·3^(k−1). Since R_2 contains R_1 by taking the last new vertex as a universal sink, a two-rung symmetry must be among the earlier within-block permutations; the test eliminates any within-block reflection. This proves the claimed exact group law for every k.

## Independent finite replay

The exhaustive one-rung scan gives 7, 56, 932, 31244 distinct labeled response tables at orders 3,4,5,6; 1, 8, 92, 1584 unordered alias pairs respectively. For every such pair the next response table separates after one of the n possible single-out-neighbor first attachments. This finite observation does not assert that all higher-order pairs separate this way. It complements the same six-vertex alias count independently found in the live thread.

```js
function sig(n, mask){const full=(1<<n)-1, adj=Array(n).fill(0);let b=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++,b++)if(mask>>b&1)adj[i]|=1<<j;else adj[j]|=1<<i;
const S=new Int32Array((full+1)*n),E=new Int32Array((full+1)*n);
for(let a=1;a<=full;a++)for(let i=0;i<n;i++)if(a>>i&1){let c=a^(1<<i);if(!c){E[a*n+i]=1;S[a*n+i]=1;}else for(let j=0;j<n;j++)if(c>>j&1){if(adj[i]>>j&1)S[a*n+i]+=S[c*n+j];else E[a*n+i]+=E[c*n+j];}}
const w=[],out=Array(n).fill(0),h=E.slice(full*n).reduce((a,b)=>a+b,0);
for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){let v=0;for(let a=1;a<full;a++){const c=full^a;v+=E[a*n+i]*S[c*n+j]+E[a*n+j]*S[c*n+i];}w.push(v);if(adj[i]>>j&1)out[i]+=v;else out[j]+=v;}
return {key:[h,...w,...out].join(',') ,adj,w,out,h};}

function extend(A,x){let n=A.length,y=0,k=0;for(let i=0;i<n;i++)for(let j=i+1;j<=n;j++,k++){const v=j===n? !(x>>i&1):A[i]>>j&1;if(v)y|=1<<k;}return y;}
for(let n=3;n<=6;n++){
 const M=new Map();let pairs=0;
 for(let a=0;a<1<<(n*(n-1)/2);a++){
  const z=sig(n,a),q=M.get(z.key)||[];
  for(const w of q){
   pairs++;
   if(!Array.from({length:n},(_,i)=>i).some(i=>sig(n+1,extend(w.adj,1<<i)).key!==sig(n+1,extend(z.adj,1<<i)).key))throw Error("not separated");
  }
  q.push(z);M.set(z.key,q);
 }
 console.log(n,M.size,pairs);
}
console.log([2,5].map(mark=>sig(5,extend(sig(4,extend(sig(3,mark).adj,1)).adj,2)).h));
```

The reusable lesson is that a coarse response can gain spurious automorphisms, and a marked continuation removes them. It establishes an exact branching construction and why one-rung invariants alone cannot price the second rung, not an exact-height realization of the outstanding odd spectrum.
