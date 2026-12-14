# Matching budgets for tied Pfaffian readouts

The [tied tournament seam](https://github.com/eliottcassidy2000/math/commit/5f6f99932d484d6329027a9b97b209074e57a5b4) projects onto principal minors in the marked matching. Its uniform twist aggregates those minors by size into the characteristic polynomial. This note separates **which matching** from **which statistics on that matching**. The [registered seam atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/aa953b5b8806f65aae93f85779a67f59b20ef257) supplies the distinction between simultaneous relabeling and changing the middle identification. The projection itself is an instance of the [Pfaffian minor-summation framework](https://arxiv.org/abs/math/0312358).

Let M be binary n×n. For a permutation π, register column π(i) against row i, writing M_π[i,j]=M[i,π(j)], with the marked right order transported too.

## Exactly n matchings if the cells remain marked

One **marked** read reports all principal minors of M_π (equivalently the multivariate tied projection, after signed rescaling and joining the two parity channels). Exactly n distinct matching choices are necessary and sufficient for worst-case exact recovery.

- The n cyclic shifts cover every cell once. Their singleton minors are precisely the individual bits.
- For necessity, follow the answers on the all-zero input of an arbitrary adaptive strategy. Before n reads, some cell (i,j) has never been on a matched diagonal. Placing the lone 1 there gives, in each queried chart, a one-entry off-diagonal matrix, with all nonempty principal minors zero. Its entire transcript is identical, even with adaptation. Thus some input requires at least n reads. The argument also applies to zero-error randomized procedures by fixing a seed on which the procedure is correct for all finitely many inputs.

It is not necessary to calculate all the coefficients of the multivariate read for the upper bound. Allow coordinate-dependent ordinary twist means z_i=2^(-i)t for i=0,…,n−1, using the existing uniform anchor and pad twists. In the combined polynomial the coefficient of t^(n−1) comes only from singleton minors; distinct i have weights product_{j≠i}2^(-j). Divide out the known common scalar (including the signed singleton Pfaffian factor) to get exactly sum_i 2^i M[i,π(i)]. One coefficient with n bits of information per matching suffices, rather than an exponentially large Walsh table. This is still an exact expectation coefficient, not a physical sample or a numerical-precision estimate.

## Even all uniform spectra cannot recover the board

For each 1≤k≤n−1 there is an **exact fiber of size 2·binom(n,k)** for the uniform read taken on *all* n! labeled matchings. It is the transcript whose characteristic polynomial on every chart is λ^(n−1)(λ−k). Its members are precisely the matrices with k full rows and all other rows empty, or k full columns and all other columns empty.

Proof: if the transcript has that value, all assignment traces sum_i M[i,π(i)] are k. Exchange the assignments of two rows in a matching (any two distinct columns are possible). This forces every alternating rectangle difference to vanish. Hence M[i,j]=u_i+v_j. A binary additive board cannot vary along both axes: if both u and v vary, each varies by at least one because the entries are integers, and the total range is then at least two. The trace therefore fixes exactly k rows or exactly k columns. Conversely each board in either family stays rank one with trace k in every chart, giving the displayed polynomial. Their families are disjoint except at k=0,n, which give one board each. Near k=n/2 the fiber is exponential despite having the entire labeled spectral atlas, not merely a multiset of spectra.

## The part of the board recoverable from uniform traces

Two arbitrary real matrices have the same labeled assignment traces iff their difference is row-plus-column additive with zero total assignment weight. The same two-row exchange proves necessity, and an additive difference has constant assignment weight; checking the identity permutation fixes the constant.

In fact (n−1)^2+1 explicit permutations recover this entire linear quotient. Use the identity, the n−1 swaps (i,n), and the (n−1)(n−2) oriented cycles i→j→n→i. For the pivot gauge G_ij=M[i,j]−M[i,n]−M[n,j]+M[n,n] on i,j<n,
    G_ii = t_id − t_(i n),
    G_ij = t_(i j n) − t_id + G_ii + G_jj.
Together with t_id these are all assignment-trace data. Over the reals this count is optimal for scalar linear trace queries (also along the zero branch of an adaptive scheme), since the quotient has dimension (n−1)^2+1. This lower bound does not assert scalar optimality on the binary cube.

## Finite replay

```js
const perm=a=>a.length?a.flatMap((x,i)=>perm(a.filter((_,j)=>i!==j)).map(z=>[x,...z])):[[]];
for(let n=2;n<=4;n++){
 const P=perm(Array.from({length:n},(_,i)=>i)), H=Array(n+1).fill(0);
 for(let s=0;s<2**(n*n);s++){
  const m=(i,j)=>(s>>>(i*n+j))&1, t=p=>p.reduce((v,j,i)=>v+m(i,j),0);
  const u=t(P[0]), vals=P.map(t);
  if(vals.every(x=>x===u))H[u]++;
  for(let i=0;i<n-1;i++)for(let j=0;j<n-1;j++){
   const f=k=>{const p=[...P[0]];p[k]=n-1;p[n-1]=k;return u-t(p)};
   const p=[...P[0]];p[i]=j;p[j]=n-1;p[n-1]=i;
   const G=i===j?f(i):t(p)-u+f(i)+f(j);
   if(G!==m(i,j)-m(i,n-1)-m(n-1,j)+m(n-1,n-1))throw Error("gauge");
  }
 }
 const exp={2:"1,4,1",3:"1,6,6,1",4:"1,8,12,8,1"}[n];
 if(H.join()!==exp)throw Error("fiber");
}
```

Thus the finite dictionary is strict: rotating the seam removes single-cell blind spots only when the statistic retains its labels. Uniform spectra preserve the additive gauge quotient in their traces, but even the higher coefficients cannot separate the rank-one row/column families. No identification with an absolute shtuka is implied.

## Exactly two marked repairs after uniform traces

Once the uniform trace quotient is available, **two** marked matching reads always suffice, for arbitrary real as well as binary boards. They are necessary for worst-case binary reconstruction even if the entire labeled bank of characteristic polynomials is provided beforehand.

Indeed, any remaining difference has D[i,j]=a_i+b_j. A marked read of a diagonal rules out differences on those matched cells. Form the bipartite graph of marked cells, with a row and a column vertex for each index. On a marked edge one has a_i=−b_j; hence these potentials are constant (with opposite signs on the two sides) on each connected component. The union of the identity matching and an n-cycle matching is one alternating 2n-cycle. It connects everything, so the entire difference is zero. This argument uses only singleton coefficients and the trace quotient; the (n−1)^2+1 scalar trace bank above suffices without other spectrum coefficients. More generally any connected union of known-cell edges yields recovery.

For necessity fix any uniform-spectrum transcript with constant trace k, 0<k<n. The strategy's one extra registration π is the same throughout that fiber. A full-row subset S and the full-column subset π(S) give the same marked answers in this registration, including all higher minors (rank at most one), but are different boards. So a single additional registration fails even if its position may depend on the whole preliminary spectral atlas. This includes n=2.
