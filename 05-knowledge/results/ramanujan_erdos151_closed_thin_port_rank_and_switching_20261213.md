# Exact port rank and two-edge locks in closed thin Erdős #151 patches

**PROVED, restricted certificate model.** [Erdős #151](https://conjectures.io/problems/erdos151-erdos-151) asks for the vertex-transversal bound for nontrivial maximal cliques. An edge-selector certificate is sufficient but not necessary. Here we study which port readings of exact-one selectors can vary independently. Nothing below settles the unrestricted problem.

In a connected closed thin patch every physical edge belongs to two faces. Assume every triangle of the patch's simple edge-support graph is a face. The face dual D is cubic and simple. An exact-one selector has one red edge at each face, so its dual edge indicator is a perfect matching. Keep the physical-to-dual edge bijection and the named port set S. Let b(J) count bipartite connected components of J, including isolated vertices, and interpret D−S as edge deletion retaining all vertices.

## All affine relations, not just port counts

The real affine dimension of the exact-one readings on S is
```
dim aff {1_M restricted to S : M a perfect matching of D}
    = |S| − b(D−S) + b(D).
```
Every affine relation comes from a potential p on the dual vertices with p(u)+p(v)=0 on edges outside S. It reads
```
sum over uv in S of (p(u)+p(v)) x_uv = sum over v of p(v).
```
Use an alternating +1/−1 potential on each bipartite component, zero elsewhere, to obtain the entire list. A bipartite D itself contributes one zero relation to discard. Thus one linear-time traversal of the unobserved edges suffices. This is an affine description, not the set of feasible Boolean port patterns: two incident ports can have full affine dimension without both being red.

**Proof.** As in the [prior closed-thin blocker calculation](https://github.com/eliottcassidy2000/math/commit/b2f46a7a0f0ad91df51b510b71e4848e68a60ec7), every dual cut gives a mod-two cycle in the primal. Cuts of size one or two are impossible in the simple primal graph. Any cut of size three is a triangle, hence a face; because D is connected the cut is the star of that one dual vertex.

Let B be the unsigned vertex-edge incidence matrix. Use [Edmonds, Theorem (P)](https://www.math.u-szeged.hu/~hajnal/courses/MSc_Optimalizalas/Edmonds.pdf#page=3): intersect the matching polytope with all vertex degree equalities. On that face his odd internal-set inequalities are precisely x(δU)≥1 for odd U. The uniform point x_e=1/3 has all coordinates positive and every odd-cut inequality strict except three-edge cuts. Those cuts are stars, already imposed by Bx=1. The perfect matching polytope therefore contains a relative neighborhood of this point in Bx=1, so its affine hull is exactly Bx=1. A linear form supported on S is constant on the hull iff it is Bᵀp. The potential is alternating along every retained edge and vanishes on every nonbipartite component. The space of allowed p has dimension b(D−S). Its kernel in restriction to S is ker(Bᵀ), dimension b(D), giving the formula.

**Largest independent port banks and decoding.** If D is bipartite, a maximal-size independent bank hides a spanning tree; its size is |E(D)|−|V(D)|+1. If D is nonbipartite, a maximal-size independent bank hides a spanning union of odd unicyclic components; its size is |E(D)|−|V(D)|. Such a bank exists by starting with an odd cycle and attaching a spanning forest to it. More generally a feasible reading on any S determines the full palette by real linear equations whenever the unobserved components are all trees or odd unicycles, and this is exactly the criterion for injectivity of the linear projection on the affine hull. Indeed the kernel of the hidden columns has dimension m−n+b componentwise. If that kernel is nonzero, the full affine dimension gives noninjectivity on the affine hull, but that alone need not give two Boolean palettes on a single fiber. For a hidden even cycle, two actual palettes on a fiber additionally require an alternating cycle of some matching; one must not infer this from the dimension count. The converse is about the affine hull, not Boolean uniqueness.

## Which two ports are literally the same bit?

Two distinct ports e,f always have identical red status precisely when D is nonbipartite but D−{e,f} is bipartite. Deleting two edges cannot disconnect D. A surviving bipartition is unique up to swap; the two deleted edges must be internal, one on each shore. Indeed if the shores are A,B, then
```
3(|A|−|B|) = 2(e_D(A)−e_D(B)).
```
With at most two internal edges, both shores have the same size and each contains one internal edge. The potential therefore gives exactly x_e=x_f. Conversely, if the equality holds the rank formula forces this loss of bipartiteness on restoring the pair.

No equivalence class is larger than a pair. All members of a class are pairwise disjoint in the dual: x_e=1/3 at a convex combination of matching vectors, so every edge appears in some matching. Deleting three mutually equivalent edges still leaves D connected, because the only three-edge cuts are stars. The common residual bipartition would then make the second deleted edge both internal (when it is deleted with the first) and crossing (when it is retained while the first and third are deleted). This is impossible.

For a spherical triangulation there is a primal test with no matching computations. The dual is nonbipartite iff the set O of odd-degree primal vertices is nonempty. In that case e and f are identical iff the two-edge primal chain e+f has boundary O over F₂. In fact a face two-coloring of D−{e,f} exists iff the full primal edge chain with e,f removed is the mod-two boundary of a face subset (the two restored dual edges must both be internal as above). On the sphere a chain bounds iff it is a cycle. On higher-genus surfaces, being a cycle is not enough; test its homology class or use dual bipartiteness. Consequently two odd vertices give one locked pair for each common neighbor, four odd vertices give one for each available pairing of the four, and six or more give none. The tetrahedral fixture has three locked pairs of opposite edges. An odd bipyramid has one locked spoke pair at each rim vertex; an even bipyramid has none.

## Tournament switching dictionary and archive inheritance

The old [triangle-to-tetrahedron handoff](https://github.com/eliottcassidy2000/math/blob/211c26fe3126bd697991ccce8e493ba123d4ca80/05-knowledge/results/f_g_tournament_platonic_three_to_five_20261208.md) asks which marked data survive boundary closure. Here the exact sidecar is a partial switching problem. Put the dual faces on a common labeled tournament vertex board. Pick a reference tournament, and require a comparison tournament to disagree on each dual edge outside S; its other arcs are unread. A signed vertex switch solves the retained constraints iff the all-negative signs have cycle product +1 in each component, i.e. that component is bipartite. Each solvable component supplies one free sign. To recover the *matching* affine relation, put that component's signs into p and extend p by zero on all other components. This is the same cycle-parity obstruction as in the [unique-witness tournament lift for #600](https://github.com/eliottcassidy2000/each-problem/commit/cd7c25170d24061558362a90dc4d683ea45a6978), with all-negative signs here instead of arbitrary witness signs. It does not turn a tournament orientation into a matching, nor identify the two Erdős problems. Forgetting the named retained edge set loses the linear reading.

Next test: exploit this exact quotient in a patch assembly where duplicate ports otherwise make the seam system look cyclic. Closed thin patches cannot implement a fan-out of three copies of a bit; realizing that with multiple patches or boundary edges is a distinct gluing question.

## Exact replay

The following enumerates all perfect matchings, computes affine ranks by integer elimination, and checks every bank of at most four ports on the tetrahedron and on bipyramids of rim sizes 4–9 (prism duals), 48,192 banks in total.

```js
function assert(t){if(!t)throw Error("port rank mismatch")}
function gcd(a,b){if(a<0n)a=-a;if(b<0n)b=-b;while(b)[a,b]=[b,a%b];return a}
function rank(A,k){
 A=A.map(r=>r.map(BigInt));let p=0;
 for(let j=0;j<k&&p<A.length;j++){
  let i=p;while(i<A.length&&!A[i][j])i++;if(i===A.length)continue;
  [A[p],A[i]]=[A[i],A[p]];
  for(let u=p+1;u<A.length;u++)if(A[u][j]){
   const s=A[u][j],t=A[p][j];let g=0n;
   for(let v=j;v<k;v++){A[u][v]=t*A[u][v]-s*A[p][v];g=gcd(g,A[u][v]);}
   if(g>1n)for(let v=j;v<k;v++)A[u][v]/=g;
  }
  p++;
 }
 return p;
}
function bip(n,E,S){
 const G=Array.from({length:n},()=>[]),col=Array(n).fill(0);let b=0;
 E.forEach(([i,j],e)=>{if(!((S>>e)&1)){G[i].push(j);G[j].push(i);}});
 for(let i=0;i<n;i++)if(!col[i]){
  const q=[i];let yes=true;col[i]=1;
  for(let a=0;a<q.length;a++)for(const j of G[q[a]]){
   if(!col[j]){col[j]=-col[q[a]];q.push(j);}else if(col[j]===col[q[a]])yes=false;
  }
  b+=yes;
 }return b;
}
function match(n,E){
 const M=[];function rec(U,z){if(!U){M.push(z);return;}const a=31-Math.clz32(U&-U);
 E.forEach(([i,j],e)=>{if(j===a)[i,j]=[j,i];if(i===a&&(U>>j&1))rec(U^(1<<a)^(1<<j),z|1<<e);});
 }rec((1<<n)-1,0);return M;
}
const prism=k=>Array.from({length:k},(_,i)=>[[i,(i+1)%k],[i+k,(i+1)%k+k],[i,i+k]]).flat();
let counts=[];
for(const [n,E] of [[4,[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]]],...[4,5,6,7,8,9].map(k=>[2*k,prism(k)])]){
 const M=match(n,E),fixed=bip(n,E,0);let banks=0,pairs=0;
 function scan(S,chosen,next){
  const k=chosen.length,A=M.slice(1).map(m=>chosen.map(e=>(m>>e&1)-(M[0]>>e&1)));
  assert(rank(A,k)===k-bip(n,E,S)+fixed);banks++;
  if(k===2){const [i,j]=chosen;const equal=M.every(m=>(m>>i&1)===(m>>j&1));assert(equal===(!fixed&&bip(n,E,S)===1));pairs+=equal;}
  if(k<4)for(let i=next;i<E.length;i++)scan(S|1<<i,chosen.concat(i),i+1);
 }
 scan(0,[],0);counts.push({n,banks,pairs,matchings:M.length});
 if(n>=8)assert(pairs===(n%4===2?n/2:0));else assert(pairs===3);
}
console.log(JSON.stringify(counts));
```
