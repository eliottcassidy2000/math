# An intrinsic tournament slice retains the exterior loop

This refines the [marked nerve encoder](https://github.com/eliottcassidy2000/math/commit/a29c0f41ccaf83a9f75ef96a82771272e5bebf83) and the [marked-interface atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/474ef371ed2f954f5a286327cce422376c642589). The new feature is that the tournament locates the marks itself. Then deleting the two pure shores from the pivot link, rather than taking the entire link, recovers the missing topology.

## Intrinsic pivot

Let a nonempty finite complex K be given by m vertex rows and f generating face columns. Put a nonempty column first. Take a ≥ max(m+1,f+1), b=2a+1 and n=3a+2. Use a transitive ordered bank X of size a (unused row first), one pivot v, and a transitive ordered bank Y of size b. In Y put a−1 empty columns, the f generating columns, then a+2−f empty columns. Orient X→v→Y. Between X and Y, orient x→y precisely for incidence ones, and y→x otherwise.

The ordered walk X,v,Y closes since the last y beats the first x; hence the board is strong. Each x has outdegree at most a+f ≤ 2a−1. Column j, indexed from zero, has outdegree b−1−j+a−|F_j|, where F_j is its incident row set. This exceeds b for the leading empty columns and is less than b for all remaining columns (at j=a−1 use the first nonempty face). Thus v is the unique vertex of outdegree b=(2n−1)/3. Its in- and out-neighbors recover X and Y, and their incidences recover K after discarding unused rows. No labelled pivot, order, or witness bank is needed by the decoder.

## One open part of the link, one geometric readout

Let L be the link of v in the complex of transitive subsets, and h the sum of the Y barycentric coordinates. A mixed simplex has nonempty supports S⊆X and U⊆Y with every crossing comparison pointing forward from S to U: any backwards one makes a directed triangle with v. Hence h=1/2 has a product cell Δ(S)×Δ(U) for each such rectangle. In fact the entire part 0<h<1 is canonically the product of that level and (0,1): normalize the X and Y coordinates separately and record h. The homeomorphism commutes with shore-preserving inclusions. Thus there is no tuned slicing parameter; any interior level, or removal of the two pure shores, works.

Project the product-cell face poset to the nonempty face poset of K by (S,U)↦S. The inverse image of the lower ideal at A is contractible: choose y_A with A⊆F_{y_A}, then use the pointwise poset maps (S,U) ≤ (S,U∪{y_A}) ≥ (S,{y_A}) ≤ (A,{y_A}). The poset fiber theorem gives a homotopy equivalence. This is the [relation rectangle construction](https://arxiv.org/abs/2207.02018) realized inside a link of an unlabeled strong tournament. The opposite projection similarly recovers the dual Dowker complex. The full L is the union of h≤1/2 and h≥1/2, each contractible by shrinking the opposite bank's mass. The two inclusions of the middle section are cofibrations (subdivide the cells). Thus L is homotopy equivalent to the suspension of the middle section.

## Induced growth and Alexander's exteriors

For any nested sequence of finite nerves, retain each previous generating column as the same subset even when it is no longer maximal. Append vertices and generators without moving the first nonempty generator relative to other real generators. Increase a so the number a+2−f of trailing empty columns never decreases. Insert additional leading empties before the real generators, and keep the first unused row and last empty column as the cycle's endpoints. All older comparisons are unchanged. The intrinsic pivot stays the very same vertex. Projection to row faces commutes with these inclusions, so in the union the mixed section models the nerve tower, not just its separate stagewise types. The full link in the union has the same two contractible halves, with intersection the mixed section.

Apply this to the nested rational-ball nerves of the round and [Alexander horned](https://pmc.ncbi.nlm.nih.gov/articles/PMC1085500/) exterior components, as in the marked encoder. In both cases the mixed section has the exterior's homotopy type. The round exterior in S³ is contractible; the horned exterior has a nontrivial fundamental group. Both are connected and acyclic by Alexander duality and separation, so both full limiting pivot links are contractible (their suspensions are simply connected acyclic CW spaces). The readout does not claim a literal sphere embedding, equality of the two tournaments' Hamiltonian path counts, or a solution to Chan–Pak.

## Replay

Node.js, no dependencies. The tests check the actual arc matrix, not just the displayed degree formula. They verify 65,535 boards and 983,025 nonempty face tests.
```js
const assert = require('node:assert/strict');
for (let M = 1; M < 65536; M++) {
  const m=4, f=4, a=5, b=11, n=17, v=a;
  const cols=Array.from({length:f},(_,j)=>(M>>(4*j))&15);
  const k=cols.findIndex(c=>c);
  [cols[0],cols[k]]=[cols[k],cols[0]];
  const F=[...Array(a-1).fill(0),...cols,...Array(b-(a-1)-f).fill(0)];
  const adj=Array.from({length:n},()=>Array(n).fill(false));
  for(let i=0;i<n;i++) for(let j=i+1;j<n;j++) {
    const forward=i<v&&j>v ? i>0&&!!(F[j-v-1]&(1<<(i-1))) : true;
    adj[i][j]=forward; adj[j][i]=!forward;
  }
  assert.deepEqual(adj.flatMap((r,i)=>r.filter(Boolean).length===b?[i]:[]),[v]);
  for(let i=0;i<n;i++) assert(adj[i][(i+1)%n]);
  for(let S=1;S<16;S++){
    const expected=cols.some(c=>(c&S)===S);
    const observed=adj[v].some((isOut,y)=>isOut&&[0,1,2,3].every(i=>!(S&(1<<i))||adj[i+1][y]));
    assert.equal(observed,expected);
  }
}
console.log('65,535 matrices: intrinsic pivot, spanning cycle, 983,025 face tests passed');
```
