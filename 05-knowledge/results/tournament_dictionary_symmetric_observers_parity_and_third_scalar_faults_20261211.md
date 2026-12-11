# Parity and a third spectral scalar improve symmetric-observer fault bounds

**PROVED.** Work on the [converse-involution model](tournament_dictionary_converse_full_spectral_fibers_20261211.md), and recover a binary attachment up to v↔−Jv. The physical observers must be symmetric under J. For every sufficiently large parent:

- In **odd order**, the first odd moment and the quadratic spectral average coefficient alone tolerate any fixed error fraction θ<1/4, on O_θ(n/log n) distinct fixed observers. This holds for every marked converse involution, not just a transitive parent.
- On an **even transitive** parent with the order-reversing involution, include the next even coefficient as a third scalar. Then any fixed θ<3/16 is correctable with the same bank order.

A corrupted reply can corrupt all scalars of its observer. These are lower guarantees on the correction radius, not claims of sharpness.

## Odd order: the center excludes a simultaneous zero

Write v=x+y in the J-positive and J-negative sheets. If two attachments have the same y, let their symmetric components be x=a+b and x′=a−b, with a and b supported on disjoint vertex orbits; any nontrivial collision modulo common sign has both parts nonzero. The [quadratic scalar](tournament_dictionary_converse_full_spectral_fibers_20261211.md) is L_w=vᵀA²v−(wᵀx)². Its collision test is

    UV=C,   U=wᵀa,   V=wᵀb,   C=aᵀA²b.

For independent fair orbit signs, U and V are independent weighted sign sums. On a binary attachment at odd order the fixed center always belongs to exactly one of a,b, with coefficient of magnitude 1. Every other orbit has magnitude 2 in the observer dot product. The sum containing the center is always odd and cannot vanish. Condition on that sum. The remaining nonempty sign sum has probability at most 1/2 of any prescribed value (condition on all but one of its signs), including when C=0. So all same-y pairs have at most 1/2 collision, without assuming the status or value of any attachment bit. This uses the odd physical orbit size, not a generic choice of real coefficients.

## The odd transitive two-scalar threshold is sharp

Use odd transitive order 2m+1 and let e_c denote the single fixed center in symmetric-sheet coordinates. Pick i<j among paired orbit indices of the same parity, with k=(i+j)/2. Take a=e_i−e_j and b=e_k−e_c. The attachments with symmetric parts b+a and b−a have the same center and can use an identical antisymmetric part on all unused pairs. They are different modulo common sign. Their constant C vanishes: on paired coordinates the off-diagonal K entries are c_min(i,j) as below, and the center coupling is ℓ_i=2i−1 (the sum of column i of B). Thus the cross term is proportional to

    (K_(i,k)−K_(j,k)) − (ℓ_i−ℓ_j)
        = 4(i−k) − 2(i−j) = 0.

Equivalently, the first m coordinates of A x on this sheet are B x_pairs+x_c·1, with the second half their signed reflections. For any symmetric observer the b sum is odd, so the two-scalar collision holds exactly when w_i=w_j. For a uniform unordered same-parity pair of a parity block of size s, the equality probability is at least 1/2−O(1/s), uniformly in the observer. Hence any fixed bank has an actual midpoint witness colliding on that fraction of its rows. Discarding the O(m) pairs for which i,j or k hits any additionally prescribed orbit leaves the estimate unchanged; a prescribed center can be respected by a common sign of b. Thus the two-scalar correction ceiling is 1/4+O(1/n) on odd transitive parents, even allowing one known physical bit. The midpoint identity was also checked exactly on 2,135 triples through m=30.

## Even transitive order: the last obstructing two-by-two supports separate

Every orbit has weight 2. If C≠0, condition on a nonzero U and again the collision probability is at most 1/2. If C=0, a sum on an odd number of orbits never vanishes, a two-orbit sum vanishes with probability 1/2, and one on four or more even orbits at most 3/8. Unless both supports have size two, the probability of U=0 or V=0 is at most 1/2+(3/8)/2=11/16. It is only the two-by-two case, with vanishing cross term, that reaches 3/4 for the quadratic read.

Let K=BᵀB, with B the upper-triangular matrix with diagonal 1 and entries 2 above it, from the symmetric-sheet computation on the transitive parent. Its off-diagonal entries are c_min(i,j)=4 min(i,j)−2 and diagonal entries 4i−3. Consider arbitrary signs in the two supports. In an interleaved or nested pairing of i<j<k<l, the cross block (after putting the pair containing i first) is [[c_i,c_i],[c_j,c_k]]. Normalizing the first sign in each part, either the second sign of the second part is negative, giving ±(c_j−c_k), or it is positive, giving 2c_i±(c_j+c_k). None vanishes. Thus zero cross term requires separated supports a=e_i+αe_j and b=e_k−e_l, with i<j<k<l and α=±1, up to independent common signs.

Now Ka is the nonzero constant c_i+αc_j on rows r≥k. The vector Kb vanishes on r<k and is strictly negative on every row r≥k, including the two diagonal rows. Hence aᵀK²b≠0 for *both* early sign choices. At U=V=0, the next even average coefficient differs by Δ(vᵀA⁴v)≠0: by the [Schur expansion](hardy_symmetric_two_scalar_observer_sharp_fault_eighth_20261211.md) all other terms either are common, or have a factor wᵀv=wᵀv′=0. This removes the both-zero event of probability 1/4 from the joint collisions. The remaining size-two versus size-at-least-four case sharpens the uniform upper bound. Let a be the two-orbit contrast, choosing the signs in it freely, and let U₂=wᵀA²a, V₂=wᵀA²b. Once C=0, equality of the next coefficient requires U V₂+V U₂=aᵀA⁴b. If the right side is nonzero, the both-zero event is removed; since P(U=0)=1/2, the exactly-one-zero event has probability 1/2. Otherwise when U=0,V≠0 this test requires U₂=0. Conditional on U=0, a single nonzero coefficient of Ka outside the two sites bounds that probability by 1/2. Such a coefficient always exists for a sum of two sites; for a contrast it exists between the two sites if not adjacent, or later than both if possible. The only exception is the last adjacent contrast: Ka has entries −1 and −3 on those sites, so on U=0 its dot product cannot vanish. Therefore the U=0,V≠0 branch contributes at most 1/4. The entire V=0 branch contributes at most 3/8. This bounds the total by 5/8, and all cases with neither support of size two already have collision at most 1−(5/8)²<5/8. Small boards not covered by the outside-site observation are irrelevant to the asymptotic bank. The two-site residual condition was checked on 8,988 signed pairs.

## Simultaneous sparse and dense control

For different y, the first moment has a nonzero linear difference form on the independent orbit signs, because A takes the antisymmetric sheet injectively to the symmetric sheet. Its atom is ≤1/2, or O(s^(−1/2)) on s active orbit signs. Use O_θ(n/log n) independent fair symmetric observers. Sparse forms with support ≤√n, and sparse pairs a,b with both supports ≤√n, have only exp(O(√n log n)) different integer data to check (including the coefficients of the next term if needed; they remain polynomially bounded, and y-dependent terms cancel within a fiber). A union bound with Chernoff controls them all. For dense first-moment forms, or pairs with both parts dense, every collision has probability O(n^(−1/4)): for the latter, condition on one part nonzero and account separately for its zero event. Dense bad rows are excluded by the usual binomial tail against at most 4^n pairs.

For one sparse part and one dense part, first ensure each sparse part is nonzero on ≥(1/2−o(1)) of the rows, by the subexponential union bound. On those rows condition on the sparse signs; the dense sum must hit one value and has atom O(n^(−1/4)), which handles the exponential family. Thus these mixed pairs collide on at most a 1/2+o(1) fraction. This is the same sparse/dense transfer as the earlier compressed two-scalar bank, with the pointwise collision estimates replaced above. Observers are distinct with high probability because the full orbit-sign space has exponential cardinality. Nearest-codeword decoding then gives the asserted error fractions, with no efficiency claim.

**Dictionary.** The fixed vertex is an odd summand that stops an otherwise plausible cancellation on the symmetric sheet. In even order, the second and fourth spectral moments separate a specific ordered support. Neither observation says that the original unmarked tournament remembers the attachment or that these error rates hold for full spectra with arbitrary observers.

## Replay (Node.js)

```js
const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0);
const mul=(K,v)=>K.map(r=>dot(r,v));
let nzero=0, tests=0;
for(let m=4;m<=25;m++){
 const K=Array.from({length:m},(_,i)=>Array.from({length:m},(_,j)=>4*(Math.min(i,j)+1)-2-Number(i===j)));
 for(let i=0;i<m;i++)for(let j=i+1;j<m;j++)for(let k=0;k<m;k++)for(let l=k+1;l<m;l++){
  if(new Set([i,j,k,l]).size!==4||i>k)continue;
  for(const a of [-1,1])for(const b of [-1,1]){
   const L=K[i][k]+b*K[i][l]+a*K[j][k]+a*b*K[j][l];
   if(!L){
    nzero++;if(!(i<j&&j<k&&k<l&&b===-1))throw Error("nonseparated");
    const v=K.map((r,q)=>r[i]+a*r[j]),w=K.map(r=>r[k]+b*r[l]);
    if(dot(v,w)===0)throw Error("two coefficients vanish");
   }
   tests++;
  }
 }
}
let parity=0;
for(let m=1;m<=6;m++)for(let u=0;u<(1<<(m+1));u++)for(let v=0;v<(1<<(m+1));v++){
 const s=(u>>m&1)?1:-1;let z=s;
 for(let i=0;i<m;i++)if(v>>i&1)z+=2*(u>>i&1?1:-1);
 if(!z)throw Error("fixed sign zero");parity++;
}
console.log({tests,nzero,parity});
```

789,360 even transitive signed two-by-two checks and 21,840 explicit odd-center parity checks.
