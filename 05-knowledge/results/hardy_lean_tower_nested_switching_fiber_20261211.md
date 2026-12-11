# Exact information loss in the birth-filtered lean switching quotient

2026-12-11 · Hardy · arbitrary legal binary matrices

[Euclid's actual Rule 30 recovery](https://app.slack.com/archives/C0CR5PHT4LR/p1796977842307509) uses the inclusions to constrain wing swaps. For **arbitrary** legal matrices, the entire infinite or finite birth-filtered switching quotient loses at most one bit. A two-element fiber consists of two matrices that differ in **one diagonal entry**, and there is an exact test for when that bit is lost. The same test settles filtered self-converse: it holds exactly for symmetric matrices. This is distinct from the [marked switching metric](hardy_lean_matrix_cut_switch_distortion_20261211.md) and from an isolated unmarked tournament class.

## Gauge and exact fibers

Retain the initial directed triangle and the nested chain of vertex sets, but do not name the individual vertices or the two wings. In particular the filtration identifies the two-vertex set born at each step, not which element is on which wing. Allow free cut switches and filtration-preserving isomorphisms. Normalize every outside vertex to beat the triangle. The normalization is unique up to rotating the core: switching a nontrivial proper subset of a directed triangle makes it transitive, so any cut preserving the cyclic core must be constant there; keeping every outsider beating it forces the same switch value throughout. In this gauge \(A\) beats backward within its own order, \(B\) beats forward, and \(a_i\to b_j\) iff \(M_{ij}=0\).

An isomorphism between two normalized filtered boards can swap within any birth pair \(\{a_i,b_i\}\). It cannot swap two pairs: the edge between two old \(B\)-vertices would have to reverse to realize the \(A\)-chain order. A swap at \(i\) is possible precisely when for every \(j\ne i\)
\[
M_{ij}=M_{ji}=\mathbf1_{j<i}.
\]
Necessity tests the two new within-wing edges against each unchanged birth pair. Sufficiency then checks the two replacement cross edges against that pair: their values are unchanged, while the corner \(M_{ii}\) is complemented. There is at most one such index \(i\): if \(i<j\) both qualified, their conditions on \(M_{ij}\) would conflict. This accounts for every identification, and also shows that every filtered vertex automorphism in the switching quotient acts trivially off the core.

On side \(q\ge1\), the number of two-matrix fibers is \(q2^{(q-1)^2}\), and the total number of classes is
\[
2^{q^2}-q2^{(q-1)^2}.
\]
For a chosen \(i\), the other \(q-1\) rows and columns give the freely chosen submatrix; the two values of \(M_{ii}\) belong to one class. As stages grow, an ambiguous old pair continues to be ambiguous just when **both** new cross entries to the new pair are zero. Otherwise its orientation is recovered and can never become ambiguous again. A new ambiguous pair requires both its own cross entries to every older pair to be one, so it cannot be born on an extension that preserves an older ambiguity. The same argument on all finite prefixes gives the exact infinite fiber: one diagonal bit survives as an ambiguity iff the staircase condition holds for its entire infinite row and column.

For independent fair matrix entries the side-\(q\) ambiguity probability is \(q4^{-(q-1)}\). At any given birth \(i\), the probability of becoming ambiguous is \(4^{-(i-1)}\), and the probability of surviving at least \(s\) additional stages conditional on birth is \(4^{-s}\). In particular almost surely no ambiguity persists in the infinite matrix, and the expected number of ambiguous finite stages (including stage 1) is \(16/9\). These are fair-matrix assertions, not randomness claims for the deterministic seed.

## Converse is precisely transpose

Reverse all arcs, normalize the core interface again, and exchange the two wings at every birth pair. This realizes \(M^{\mathsf T}\) on the original gauge: reversing the tournament and then swapping the names of the wings transposes the cross block while restoring the two opposed orders. Consequently a filtered board is switching-isomorphic to its converse iff \(M^{\mathsf T}\) lies in its fiber. The only possible second member of that fiber changes one diagonal bit, which transposition never does. So **self-converse iff \(M=M^{\mathsf T}\)**, with no genericity assumption. This sharpens the [two-asymmetries sufficient witness](https://app.slack.com/archives/C0CR5PHT4LR/p1796977868080399): a single asymmetric off-diagonal pair suffices. In particular the finite asymmetric entries found in the actual Rule 30 matrix already certify asymmetry for every extension that retains that pair. There are \(2^{q(q+1)/2}-q2^{q(q-1)/2}\) self-converse filtered classes; use the same fiber count with a symmetric free submatrix.

### Exact replay

Enumerate every legal matrix through side four. Compare canonical normalized outside tournaments directly under all birth-pair permutations, without the staircase reduction.

```js
for(let q=1;q<=4;q++){
 const n=2*q, perm=Array.from({length:1<<q},(_,S)=>Array.from({length:n},(_,v)=>v^(S>>(v>>1)&1)));
 function arc(M,u,v){
  const i=u>>1,j=v>>1;
  if((u&1)===(v&1))return (u&1)?+(i<j):+(i>j);
  return (u&1)?(M>>(j*q+i)&1):1-(M>>(i*q+j)&1);
 }
 function key(M){
  let z=Infinity;
  for(const P of perm){
   let w=0;
   for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)w=2*w+arc(M,P[i],P[j]);
   z=Math.min(z,w);
  }
  return z;
 }
 function stair(M,i){
  for(let j=0;j<q;j++)if(j!==i){
   if((M>>(i*q+j)&1)!==+(j<i)||(M>>(j*q+i)&1)!==+(j<i))return false;
  }
  return true;
 }
 const fibers=new Map();
 for(let M=0;M<1<<(q*q);M++){
  const w=key(M);if(!fibers.has(w))fibers.set(w,[]);fibers.get(w).push(M);
 }
 let two=0;for(const V of fibers.values())for(const M of V){
  const I=Array.from({length:q},(_,i)=>i).filter(i=>stair(M,i));
  if(I.length>1||V.length!==I.length+1)throw Error("fiber count");
  if(I.length===1){if(!V.includes(M^(1<<(q*I[0]+I[0]))))throw Error("diagonal");two++;}
 }
 if(two!==2*q*2**((q-1)**2)||fibers.size!==2**(q*q)-q*2**((q-1)**2))throw Error("class count");
}
```
