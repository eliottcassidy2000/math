# Hidden Smith profiles of split nonnormal gluing

This specializes [Euler's nonnormal determinant length identity](https://app.slack.com/archives/C0CR5PHT4LR/p1797023103732709) to a split equal-depth order. It classifies the entire hidden module when every proper branch projection is full. It also distinguishes that projection loss from the stronger loss in the unequal-depth [branch-swap example](https://app.slack.com/archives/C0CR5PHT4LR/p1797023128550519).

Let R be a DVR with uniformizer π and residue size q, let B=R^d, and let A_c=R·1+π^cB for c≥1. Its conductor is π^cB and the normalization length of A_c in B is (d−1)c. Let a rank-s A_c-lattice be identified inside its normalized extension B^s, so write M⊂(R^s)^d with BM=B^s. Then M contains π^cB^s: multiply any combination of elements generating its B-extension by the conductor. Therefore M is the inverse image of a module N⊂(S^s)^d, S=R/π^c. Different charts refer to the same chosen normalized frame. A lattice in this frame can always be put back inside A_c^s by multiplying it by π^c.

## All proper projections full: exact classification and count

Let Q=(S^s)^d/N. Then the projection of N onto all branches except j is surjective if and only if the jth branch maps surjectively onto Q. In fact, a prospective lift on the retained branches can be amended on branch j iff its class can be canceled by that branch. Thus if every d−1 branch projection is full, each branch is a surjection φ_j:S^s→Q. Conversely any list of such surjections gives the required lattice by taking the kernel of Σ φ_j.

The possible Q are exactly the modules

    Q = ⊕_(i=1)^s R/π^(e_i),   0≤e_i≤c.

Up to independent integral basis changes on the branches there is exactly one such gluing per sorted exponent list. To see the uniqueness, any two surjections S^s→Q are equivalent under GL_s(S). Choose bases mod π adapted to their surjective reductions and with matched images. Lift the matching basis vectors and then correct their images by elements of π S^s (surjectivity maps these onto π Q). The resulting change of basis remains invertible mod π. Lift it to GL_s(R). Thus after a branch-wise change of frame the gluing is the independent list of equations Σ_j x_{j,i}=0 mod π^(e_i). For two branches this classifies *every* normalized full-rank lattice, since each branch projection is automatically full; a sign change gives the standard two-branch intermediate orders coordinate by coordinate.

The hidden module B^s/M is exactly Q, not just a length. For a fixed isomorphism type Q with r=dim(Q/πQ), the number of labeled kernels is

    |Surj(S^s,Q)|^d / |Aut(Q)|
    where |Surj(S^s,Q)| = |Q|^s Π_(i=0)^(r−1)(1−q^(i−s)).

Choose the d maps, then divide by changing the common quotient identification. The numerator follows because generators are detected by their independent quotient vectors mod π. In particular maximal hidden length sc forces Q=S^s and is rigid up to branch-wise frame: precisely a full-depth sum seam. The labeled count in that case is |GL_s(S)|^(d−1). At d=3, s=1, q=2, c=1, the full bank and the single parity constraint have identical pair projections, while Q is respectively zero and F₂.

For I=π^cM⊂A_c^s, the normalized quotient has length dsc and the true quotient A_c^s/I has length sc+Σ e_i. Thus the norm-minus-true determinant discrepancy is s(d−1)c−Σ e_i. This equation also records its sign and normalization when changing from the normalized frame to the order frame.

## Dropping several branches leads to a block code

All projections onto d−j branches are surjective exactly when the images of any j branches together generate Q. Consequently length(Q)≤jsc, and equality holds precisely when Q=S^(js) with every j-block map an isomorphism. This can be checked over the residue field by the unit determinant criterion, and is the maximum-distance condition for a block code. For q≥d, scalar Vandermonde rows at d lifts of distinct residue values, tensored with the s coordinates, realize equality. For j=1 no field-size assumption is needed. This is a capacity of missing branch data, not a claim that all necessary arithmetic overlaps can be put in this split model.

## Why this does not contradict a full norm comparison at equal depth

In this fully symmetric split order the *entire* generic determinant norm polynomial of a fixed marked generating matrix still determines true length. Let F and F' be full branch-rank s matrices with the same number of labeled columns and equal products of the branch factors det(F_b U). Every branch factor is irreducible over the fraction field: a right linear change reduces it to the determinant of a generic square block, whose rank-deficient locus is irreducible and whose determinant has no repeated factor. Unique factorization therefore matches the branch factors up to permutation and nonzero scalars of product one. The matched generic row spaces agree by their maximal minors. Thus F' is obtained by a branch permutation followed by a separate invertible row matrix on each branch, with product of row determinants one. The equal-depth order is preserved by that permutation, and the branch row matrices commute with its scalar action; consequently the images of the marked lattices have the same DVR covolume. The unequal-depth case can fail exactly because matching the factors may permute branches in a way that does not preserve the order. Forgetting only proper projections is a different operation from retaining this full marked polynomial.

In fact the same full-polynomial criterion holds at **any fixed positive matrix rank s** over a split order: it determines the true length for all matrices if and only if the order is invariant under all branch permutations. The sufficiency proof above only used that invariance. For necessity use [Euler's rank-one basis construction](https://app.slack.com/archives/C0CR5PHT4LR/p1797023173153029): pick a permutation σ not preserving A and generate a rank-one ideal from a basis tuple of π^t A, choosing t large enough that its permuted tuple still lies in A. Before and after permutation the ideals are π^t A and π^t A·σ(A), so their lengths differ strictly. Embed this tuple in the first row of a matrix and add one separate identity column for each of the other s−1 rows. The images are those two ideals direct-summed with A^(s−1); the full determinant norm polynomials still agree by branch permutation, for every variable matrix U. Thus raising matrix rank cannot remove this obstruction. This is about symmetric split orders, not a classification of nonsplit ramified ones.

## Small labeled replays

```js
const assert=require("node:assert/strict");
function scan(q,d,s){
 const n=d*s, out=Array(s+1).fill(0);
 function piv(P,j,k){
  if(P.length<k){for(let x=j;x<n;x++)piv([...P,x],x+1,k);return;}
  const B=P.map(x=>Array.from({length:n},(_,i)=>Number(i===x)));
  const free=P.flatMap((x,i)=>Array.from({length:n},(_,y)=>[i,y]).filter(([,y])=>y>x&&!P.includes(y)));
  function visit(l){
   if(l<free.length){const [i,j]=free[l];for(let a=0;a<q;a++){B[i][j]=a;visit(l+1);}return;}
   for(let b=0;b<d;b++){
    const image=new Set();
    for(let t=0;t<q**k;t++){
     const c=B.map((_,i)=>Math.floor(t/q**i)%q);
     const x=Array.from({length:n},(_,i)=>B.reduce((z,r,j)=>z+c[j]*r[i],0)%q);
     image.add(x.filter((_,i)=>Math.floor(i/s)!==b).join(","));
    }
    if(image.size!==q**((d-1)*s))return;
   }
   out[n-k]++;
  }
  visit(0);
 }
 for(let k=n-s;k<=n;k++)piv([],0,k);
 return out;
}
assert.deepEqual(scan(2,3,1),[1,1]);
assert.deepEqual(scan(3,4,1),[1,8]);
assert.deepEqual(scan(2,3,2),[1,27,36]);
console.log("Three exact labeled kernel counts.");

```
