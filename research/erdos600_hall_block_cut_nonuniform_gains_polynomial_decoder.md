# Blockwise Hall decoding without bounding the gain inventory

Let the sparse Hall exit matrix have a positive rational coefficient on each of at most two parents per row. The leakage is h=min nonzero x of ||Ex||₁/||x||₁. Form the simple parent graph by forgetting row multiplicities. Suppose **each block is bipartite or is a simple odd cycle**, with at most one distinct ratio of row coefficients per edge of an odd-cycle block. Parallel rows with the same ratio can be added. Then h is computable exactly in **polynomial time**, even if the minimum gain-defect and odd-cycle-transversal counts both grow linearly. No supplied marks or bounded prime inventory are needed.

This is an alternative to the [marked FPT decoder](https://github.com/eliottcassidy2000/math/blob/21f5b70e621932791d1865e0ca63e926af92b396/research/erdos600_hall_unequal_exit_fpt_marked_gain_defects_20261214.md). It is a compact two-parent optimization result, not an Erdős #600 extremal theorem.

## The one-coordinate message

At trial rational λ minimize the homogeneous objective ||Ex||₁−λ||x||₁. Process the block-cut tree upward. Each subtree is attached through a single parent coordinate v. Assign each parent unary (one-parent rows and the trial −λ|x_v| charge) once, to the block above its child subtrees. A subtree sends either:
- a negative witness with x_v=0, which already rejects the trial globally (extend by zero); or
- the scalar c equal to its optimum with x_v=1.

In the second case its optimum for any boundary value s is c|s|, by positive homogeneity and simultaneous sign reversal, and its optimum at zero is zero. The scalar may be negative. Interactions of child subtrees are therefore absorbed as signed unary coefficients in the parent block. On a fixed boundary x_v=1 the optimum is finite if no negative anchored-zero witness exists: on each of the finitely many sign polyhedra the objective is linear; any negative recession direction would be a negative anchored-zero witness. The polyhedra are pointed because each has a fixed input orthant. Therefore in the finite case the minimum is attained at a vertex.

## Two local solvers

**Bipartite block.** Switch one side so rows become |a y_i−b y_j|, retaining all unequal coefficients. Replace every y by |y|, which cannot increase these rows and preserves every signed unary term. The boundary sign may be normalized to +1 by the global symmetry. Thus solve an ordinary linear program with nonnegative y and absolute-difference epigraphs. For the anchored-zero negative test impose Σ y_i≤1. For the unit message impose y_v=1. No magnitude gauge is needed for a bipartite block, however inconsistent its even cycles are.

**Odd-cycle block.** On each fixed sign chamber a vertex witness has one connected graph of active zero rows on its nonzero support. With anchored zero, normalize the norm on that support; otherwise the unit boundary supplies the single normalization. If the active zero-row graph had a second connected component, that component could be rescaled both ways slightly, contradicting extremality. All tree ratios then propagate as in the [active-tree certificate](https://github.com/eliottcassidy2000/math/blob/f14076d184e6ffa0c631aa4c773aacae4a7ff978/research/erdos600_hall_sparse_exit_unequal_weights_tree_and_minor_certificates_20261214.md). Signed unary terms do not change this argument because they are linear in each chamber. Enumerate singletons, proper connected intervals of the cycle and the spanning paths obtained by deleting one edge of the whole cycle. The ratio hypothesis makes each active tree determine exactly one signed vector up to scale. For the zero test retain paths not containing v; for the unit message retain paths containing v and scale to x_v=1. This is quadratic many paths, not exponential in the number of blocks.

At a component root use any vertex as boundary and test both zero and unit messages, now including its own unary. A negative value for either means λ>h. Standard rational separation from the original active-tree certificate allows exact bisection. All finite unit messages also have polynomial bit length: each witness can be chosen at an anchored chamber vertex and is described by products of input edge ratios along tree paths, joined at cut vertices, plus a polynomial number of original exit and unary terms. Thus the exact linear programs and the overall recursion have polynomial bit complexity.

For example, join arbitrarily many unequal odd triangles and inconsistent even squares at cut vertices. Each odd triangle can require its own parity deletion, and each disjoint inconsistent cycle requires a separate gain fault. Both defect counts can grow without affecting polynomiality here.

## One exit can pay for both types of fault without deleting its cost

If removing k rows makes the graph **signed-ratio consistent** (one common positive magnitude gauge and a two-color sign switch on the good rows), use that signed gauge for the whole objective, but do not remove any rows from the objective. After gauging, a marked row is either an absolute difference (Monge) or an absolute sum (potentially anti-Monge). Take a vertex cover of just the latter marked rows, enumerate labels on that cover, and leave all marked rows in the min-cut objective. Each remaining anti-Monge term has become unary or constant, while every bad magnitude row that already has the correct sign stays binary and Monge. The alphabet uses only transformed rows whose magnitude ratio is not one. Thus the **same** marked row can contribute one faulty gain and one anti-Monge edge, yet its exact leakage is still charged. This is a decoder after a signed consistent deletion set is supplied; searching for such sets is a separate graph-label problem.

## Exact replay

Two odd triangles connected by an inconsistent square, with all ten row coefficients retained. Exact global active-tree enumeration gives 1677/1402 after checking 297 candidates. At that trial the bottom, middle, and root unit messages are respectively 1758/3505, −10729/2804, and 0; no anchored-zero test is negative.

```js
const E=[[0,1,2,3],[1,2,3,5],[2,0,7,2],[2,3,2,3],[3,4,5,7],[4,5,11,3],[5,2,2,11],[5,6,3,2],[6,7,5,3],[7,5,2,7]];
const abs=x=>x<0n?-x:x;
const gcd=(x,y)=>y?gcd(y,x%y):abs(x);
const F=(n,d=1n)=>{let g=gcd(n,d);return [n/g,d/g]};
const add=([a,b],[c,d])=>F(a*d+c*b,b*d);
const mul=([a,b],c,d=1n)=>F(a*c,b*d);
const zero=[0n,1n];
const lam=F(1677n,1402n),negLam=mul(lam,-1n);
function block(rows,vertices,a,weights){
 const min=(x,y)=>x===null||y[0]*x[1]<x[0]*y[1]?y:x;
 let cut=zero,unit=null;
 function consider(X){
  let cost=zero;
  for(const [u,v,b,c] of rows){const z=add(mul(X[u]??zero,BigInt(b)),mul(X[v]??zero,BigInt(c)));cost=add(cost,[abs(z[0]),z[1]]);}
  for(const u of vertices)if(X[u])cost=add(cost,F(weights[u][0]*abs(X[u][0]),weights[u][1]*X[u][1]));
  if(X[a])unit=min(unit,mul(cost,X[a][1],abs(X[a][0])));else cut=min(cut,cost);
 }
 for(const u of vertices){const X=[];X[u]=F(1n);consider(X);}
 for(let stop=0;stop<rows.length;stop++)for(let len=1;len<rows.length;len++){
  const X=[],T=Array.from({length:len},(_,j)=>rows[(stop+j)%rows.length]);const s=T[0][0];X[s]=F(1n);
  for(const [u,v,b,c] of T)X[v]=mul(X[u],-BigInt(b),BigInt(c));
  consider(X);
 }
 if(cut[0]!==0n)throw Error(cut.map(String));
 return unit;
}
const bottom=block(E.slice(7),[5,6,7],5,{5:zero,6:negLam,7:negLam});
const mid=block(E.slice(3,7),[2,3,4,5],2,{2:zero,3:negLam,4:negLam,5:add(negLam,bottom)});
const top=block(E.slice(0,3),[0,1,2],0,{0:negLam,1:negLam,2:add(negLam,mid)});
if([bottom,mid,top].map(x=>x.map(String).join("/")).join()!=="1758/3505,-10729/2804,0/1")throw Error("message mismatch");
```

Archive parallels: [curried Euler/Zeckendorf seams](https://github.com/eliottcassidy2000/math/blob/ed4d23ae4e8c1d683aa69d3d38e25cf15b6d5ab5/05-knowledge/results/curried_euler_zeckendorf_seam_20261209.md) show when an interface cannot collapse to a scalar; here one coordinate plus sign symmetry makes collapse exact. [Rooted size change](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/rooted-size-change/README.md) keeps the actual boundary mark when changing the internal carrier. [The noisy Gram prolongation](https://github.com/eliottcassidy2000/math/blob/6c648841fecabceaf54c4639dc56de002dfff7de/05-knowledge/results/shannon_dyadic_gram_exact_prolongation_two_hidden_digits_20261212.md) similarly separates the local quadratic comparison from the seam information needed to glue it.

## Corollary: pay for the largest local defect budget, not their sum

The block-tree recursion also accepts the marked solver as a local oracle in any block. Add the child messages as unary costs. In an anchored-zero block, use its usual root-normalized alphabet with the boundary label fixed at zero. In an anchored-unit block, normalize the boundary y-coordinate to one in the magnitude gauge, and pin it to that label; the resulting physical boundary is μ_v, so divide the optimum by μ_v. The anchored chamber-vertex argument above still gives a single active tree, so the same marked alphabet is exact. A fixed boundary contributes only a unary or constant at its incident rows and does not need to be enumerated. Thus total running time is the **sum** of the marked running times for the individual blocks, with only polynomial additional work. Time is fixed-parameter in the maximum local budgets k and t, even if their global sums are arbitrarily large. For an even block the LP costs polynomial time independently of its local magnitude budget.

## Global exact replay for the eight-parent example

```js
const E=[[0,1,2,3],[1,2,3,5],[2,0,7,2],[2,3,2,3],[3,4,5,7],[4,5,11,3],[5,2,2,11],[5,6,3,2],[6,7,5,3],[7,5,2,7]];
const abs=x=>x<0n?-x:x;
const gcd=(x,y)=>y?gcd(y,x%y):abs(x);
const F=(n,d=1n)=>{let g=gcd(n,d);return [n/g,d/g]};
const add=([a,b],[c,d])=>F(a*d+c*b,b*d);
const mul=([a,b],c,d=1n)=>F(a*c,b*d);
const zero=[0n,1n];
let best=null, cert=null, checked=0;
function evalX(X,T){
 let num=zero, den=zero;
 for(const [u,v,a,b] of E){const z=add(mul(X[u]??zero,BigInt(a)),mul(X[v]??zero,BigInt(b)));num=add(num,[abs(z[0]),z[1]])}
 for(const z of X)if(z)den=add(den,[abs(z[0]),z[1]]);
 let h=F(num[0]*den[1],num[1]*den[0]);
 if(best===null||h[0]*best[1]<best[0]*h[1]){best=h;cert=T}
 checked++;
}
for(let v=0;v<8;v++){let X=Array(8);X[v]=F(1n);evalX(X,[v]);}
for(let mask=1;mask<(1<<E.length);mask++){
 const T=E.filter((_,i)=>mask>>i&1);
 const V=new Set(T.flatMap(([u,v])=>[u,v]));
 if(V.size!==T.length+1)continue;
 const X=Array(8),s=T[0][0];X[s]=F(1n);
 for(let i=0;i<T.length;i++)for(const [u,v,a,b] of T){
  if(X[u]&&!X[v])X[v]=mul(X[u],-BigInt(a),BigInt(b));
  if(X[v]&&!X[u])X[u]=mul(X[v],-BigInt(b),BigInt(a));
 }
 if([...V].every(v=>X[v]))evalX(X,mask);
}
if(best.map(String).join("/")!=="1677/1402"||checked!==297)throw Error([best.map(String),cert,checked]);
```
