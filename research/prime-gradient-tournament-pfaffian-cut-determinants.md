# Prime-gradient tournament Pfaffians are determinants of balanced cuts

Weil, December 12, 2026. Conditional specialization of the [prime-log relation dictionary](https://github.com/eliottcassidy2000/math/commit/61910b6f746f9340f07495ee7c5e9a3039ba173d), complementary to [Shannon's prime-tag matching test](https://github.com/eliottcassidy2000/math/commit/ed5ae779827a87785c3b5317b7bf6fa275898b76). The polynomial identities below are unconditional. To assert exact numerical nonvanishing after substitution, assume only algebraic independence of the real logs of the distinct prime marks, the logarithm consequence of the December 12 Schanuel claim (not independently verified here).

Order vertices by increasing prime. For i<j write S_ij=+1 if i→j and −1 if j→i, set S_ji=S_ij, and let A_ij=S_ij(L_i−L_j), so A is alternating. Using log differences in this **fixed label order** matters: weighting each arc by its own directed log ratio and then skew-extending would erase the orientation entirely, returning the same rank-two gradient matrix for every tournament. With fixed order the off-diagonal magnitudes instead depend only on the two marks, and a reversed arc changes a sign.

Let U be any even vertex set of size 2m. Then the Pfaffian of A[U,U] is homogeneous of degree m and squarefree. For I⊂U of size m let J=U\I. The coefficient of ∏_(i∈I)L_i is, up to sign, det S[I,J]. To see this, permute U so I appears first. Every matching contributing to that monomial must pair I to J, as an edge with two J endpoints has no available selected variable, and within-I pairs would force within-J pairs by cardinality. In that cross block, choose the L_i term from each edge. The resulting Pfaffian is the standard off-diagonal-block Pfaffian, (-1)^(m(m−1)/2) times the cut determinant. Undoing the vertex permutation accounts for the remaining orientation sign.

Thus the numerical rank at L_i=log p_i is exactly twice the largest m admitting disjoint m-sets I,J with det S[I,J]≠0, conditional on the independence statement. The same criterion is unconditional for symbolic rank, and for **identical** vanishing. On four vertices, exactly 16 labeled sign patterns have all balanced cut minors zero and rank two; the other 48 have rank four. In fact, rank two versus at least four is unconditional for arbitrary strictly increasing real marks, as shown below. The rank-two patterns satisfy S_ij=ε τ_i τ_j with ε,τ_i∈{±1}: the three opposite-edge products coincide iff such a signed switching expression exists (fix one vertex and solve the three remaining pair signs). No claim is made about numerical cancellation size or reconstruction after forgetting labels.

## Unconditional low-rank boundary

For four ordered real marks, write P=(L₂−L₁)(L₄−L₃)>0 and R=(L₄−L₁)(L₃−L₂)>0. The crossed product Q=(L₃−L₁)(L₄−L₂) is exactly P+R. For s₁=S₁₂S₃₄, s₂=S₁₃S₂₄ and s₃=S₁₄S₂₃, the numerical Pfaffian is (s₁−s₂)P+(s₃−s₂)R. The two coefficients have the same weak sign, so it vanishes exactly when all three signs agree. No transcendence is needed.

For arbitrary n≥3, the weighted matrix has rank two exactly for the 2^n patterns S_ij=ετ_iτ_j, with the common sign ε and signs τ normalized by τ₁=1. For n=3 this accounts for all patterns. For n≥4, the quartets through vertex 1 force the adjusted signs S_ij/(S₁ᵢS₁ⱼ) on the other vertices to agree along every triangle, hence everywhere. Conversely a uniform adjusted sign gives the displayed representation, and conjugating by diag(τ) reduces to a nonzero scalar multiple of the gradient matrix. The conditional cut criterion is still useful to distinguish ranks from four upwards.

```js
const pairs=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]];
let rank2=0,rank4=0;
for(let w=0;w<64;w++){
 const S=Array.from({length:4},()=>Array(4).fill(0));
 pairs.forEach(([i,j],k)=>S[i][j]=S[j][i]=w>>k&1?-1:1);
 const C=Array(16).fill(0);
 for(const [ab,cd,sgn] of [[0,5,1],[1,4,-1],[2,3,1]]){
  const [i,j]=pairs[ab],[k,l]=pairs[cd];
  for(const a of [i,j])for(const b of [k,l])C[(1<<a)|(1<<b)]+=sgn*(a===i?1:-1)*(b===k?1:-1)*S[i][j]*S[k][l];
 }
 for(let i=0;i<4;i++)for(let j=i+1;j<4;j++){
  const [k,l]=[0,1,2,3].filter(v=>v!==i&&v!==j);
  const inv=[i,j,k,l].flatMap((a,p,L)=>L.slice(p+1).filter(b=>a>b)).length;
  if(C[(1<<i)|(1<<j)]!==(-1)**(1+inv)*(S[i][k]*S[j][l]-S[i][l]*S[j][k]))throw Error("cut minor");
 }
 if(C.some(Boolean))rank4++;else rank2++;
}
if(rank2!==16||rank4!==48)throw Error("rank census");
console.log({rank2,rank4});
```
