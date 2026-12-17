# Sharp sparsity budget for cancellation in a coordinate Pascal view

The [joint high/low matroid cover](https://github.com/eliottcassidy2000/math/blob/bd66a1859c659a67b0817d44f82a37c26a750923/research/gauss-gilbreath-three-view-joint-high-low-rank-cover.md) measures generic weighted rank, not always physical rank with the weights fixed. In the same constant-origin coordinate model, there is a sharp answer to how many **distinct** endpoints are needed to hide a given amount of rank.

## The exact matrix bound

Over any field, let k be the maximum matching size of the support of a matrix, let r>0 be its actual rank and N its nonzero count. Write q=floor(k/r). Then

    N ≥ (2q+1)k − q(q+1)r.

The minimum is attained by r disjoint all-ones square blocks whose sizes differ by at most one and sum to k. Up to row and column permutations and zero padding, equality is possible only for that support, with each nonzero block of rank one. For example, generic rank 15 and actual rank 10 require at least 25 entries, not the rounded quadratic estimate 23. The 25-entry witness is five singleton blocks and five 2-by-2 blocks. The theorem does not require literal unit weights.

**Proof.** Take a matched k-by-k submatrix and put its matching on the diagonal. Let d_i≥1 be the number of nonzeros in its row i. In a uniform random ordering select i when it precedes all off-diagonal columns j with a nonzero in row i. The selected principal submatrix is upper triangular in that ordering with nonzero diagonal. Therefore the selected count is at most r for every order, and Σ_i 1/d_i≤r. This is the out-neighbor-only form of the [directed Caro–Wei permutation argument](https://webpages.scu.edu/ftp/sasgarli/maximum-acyclic-subgraph.pdf#page=2). See also [Golovnev–Regev–Weinstein, Lemma 3](https://drops.dagstuhl.de/storage/00lipics/lipics-vol081-approx-random2017/LIPIcs.APPROX-RANDOM.2017.46/LIPIcs.APPROX-RANDOM.2017.46.pdf) for the classical sparse nonzero-diagonal rank setting.

For each integer d≥1, (d−q)(d−q−1)≥0, or 1/d ≥ (2q+1−d)/(q(q+1)). Sum and use Σ_i d_i≤N to obtain the bound. Equality forces all nonzeros into the matched submatrix, each d_i in {q,q+1}, and the selected count constant in every order. A one-way off-diagonal arc makes that count vary on swapping its endpoints at the start of the order, so the support is symmetric. If the resulting undirected graph has an induced three-vertex path, order those vertices first: center first selects one, endpoints first selects two, and all later decisions are unchanged. Thus each connected component is a clique. There are exactly r components (one selection each); rank additivity then makes all blocks rank one. Conversely the balanced all-ones blocks attain the formula.

## Pascal endpoint realization

Use the coordinate case c=0 of the linked joint-cover note with P a power of two, P≥k+2. For each selected support edge (d,u), take one distinct endpoint D=2PK+2Pd+P+u, using 0≤d,u<k. The even view vanishes and the mixed and odd banks are the same coordinate matrix: the atom is e_d e_u^T because c=0 leaves only binom(0,0). Each edge is used once. Sort by D; the raw address order permits interpolation with fixed origin. The statement about interpolation is only geometric, not a claim that the turns occur for consecutive primes.

The cover sum is 2k and the physical sum is 2r. For the case k=15, r=10, the sums are 30 and 20. The balanced block family attains the sharp number of endpoints for every positive r≤k. The `c=0` premise matters: distinct endpoints with noncoordinate high or low vectors need not have this support-matching description, and repeated atoms can cancel for much cheaper. The following no-wrap strip gives one extension where the endpoint count stays exact.


## Fixed nonzero origins: one no-wrap strip

The [contemporaneous constant-origin rectangle](https://github.com/eliottcassidy2000/math/blob/22383af219118a5498ca901fa2c0876d5d334ffd/research/gilbreath-prime2-constant-origin-rectangle-rank-gap.md) is the rank-one equality case. The same full classification actually transfers away from origin zero on a no-wrap strip. Write fixed c=2Ps+δP+a with 0≤a<P, δ∈{0,1}. Use endpoint degrees D=2PK+2Pd+P+a+u for distinct selected (d,u), with a+u<P and 0≤u≤P−3. In the two-selector formula (even, mixed), the mixed atom is the outer product of the high column t↦binom(s,d−t) and the low column v↦binom(a,a+u−v), both mod 2. The even atom is this same outer product times δ. To see this, use Lucas on the high digits, the P digit, and the low digits. If v>a+u, the borrow makes the low remainder P+a+u−v>a on the retained bank 0≤v≤P−3, hence contributes zero. Otherwise there is no borrow; the mixed P digit is zero and the even one is one.

The low columns vanish at v<u and are 1 at v=u. The high columns vanish at t>d and are 1 at t=d. Thus the two families are independent on any crop retaining all the named pivots u and d. The two nonzero views still have exactly the coordinate-matrix rank; their identity switches from mixed/odd to mixed/even when δ switches. This preserves original endpoint counts because the two basis changes act on the entire model, not on one endpoint at a time. Enough distinct u and retained pivots are needed; no statement is made for arbitrary wrap, variable origins, or the unequal physical crops without this hypothesis.

**Archive connection.** The [mixed carry overlap atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-mixed-carry-matching-rank-and-actual-four-by-four-prime-grid.md) uses an acyclic *bipartite* support graph, where a matching cannot cancel in the determinant. Here instead a matched diagonal gives a *directed* graph on paired row/column sites; an acyclic induced set gives a triangular minor. These are distinct mechanisms with the same objective of finding a minor that cannot cancel.

## Replay

All 4,165 binary matrices through size four with nonzero named diagonal, including the 19 equality cases, checked for the bound and the block support classification. The proof covers all sizes and fields.

```js
function rank(a){let B=[];for(let v of a)while(v){let j=31-Math.clz32(v);if(B[j])v^=B[j];else{B[j]=v;break}}return B.filter(Boolean).length}
function perm(a){return a.length?a.flatMap((v,i)=>perm(a.filter((_,j)=>j!==i)).map(t=>[v,...t])):[[]]}
let checked=0,ext=0;
for(let n=1;n<=4;n++){
 let Ps=perm(Array.from({length:n},(_,i)=>i)),off=[],diag=[];
 for(let i=0;i<n;i++){diag[i]=1<<i;for(let j=0;j<n;j++)if(i!==j)off.push([i,j])}
 for(let m=0;m<1<<off.length;m++){
  let a=diag.slice(),N=n;
  for(let t=0;t<off.length;t++)if(m>>t&1){let [i,j]=off[t];a[i]|=1<<j;N++}
  let r=rank(a),q=Math.floor(n/r),B=(2*q+1)*n-q*(q+1)*r;
  if(N<B)throw Error('budget');
  if(N===B){ext++;for(let i=0;i<n;i++)for(let j=0;j<n;j++)if(a[i]>>j&1&&a[i]!==a[j])throw Error('classification')}
  for(const p of Ps){let c=0,seen=0;for(const i of p){if(!(a[i]&seen))c++;seen|=1<<i}if(c>r)throw Error('permutation')}
  checked++;
 }
}
console.log({checked,ext});
```
