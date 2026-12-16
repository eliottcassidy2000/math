# Four-vertex Moore carry: a same-rectangle spectral veto

In the [four-vertex-shore Moore-57 marking](https://github.com/eliottcassidy2000/math/blob/39265a1f19785dcbf134b04a4ce88691aa7af1ac/research/fermat-moore57-four-shore-odd-carry-sylvester-veto.md), let vertices 0 and 1 have disjoint nonempty neighborhoods of sizes k≤l, and let vertices 2 and 3 be universal to the odd opposite shore of size b. Work on the **nonzero second-carry branch only**. The following necessary conditions apply at every b, including b=9; they are not a nonexistence proof for b=9 or for Moore-57.

1. Of the eight normalized left sign masks, **1, 2, 5, 6 are impossible** for any b. The bit order is (12,13,23), with bit 1 meaning plus after normalizing signs out of vertex 0.
2. For masks 3 and 4, the two nonuniversal leak diagonals agree and the two universal leak diagonals agree. In particular **l≤2k**. The right signed clique must contain a specified eigenline *on the union of the two disjoint neighborhoods* and a specified irreducible quadratic factor modulo 7.
3. The integer, not merely mod-7, cross rectangle satisfies three short dot-product tests. In particular, for k=1 and b≥7, its two antisymmetric row differences must be orthogonal.

## The left block retains the same leakage matrix

Let S and T be the two signed clean clique matrices; let C be the 4-by-b **full** cross rectangle in units of 1/7, including ±7 in clean positions. Write L for the four-by-four block of 49 times the leakage Gram, and R for its b-by-b block. Mixed bipartiteness and the disjoint pair give zero cross blocks in the Gram and L₀₁=0. The actual commutator implies
```
SL=LS,      LC=CR,      LQ=QL,   Q=CCᵀ.
```
The last relation uses symmetry of R and the *same* rectangle on both sides. Its diagonal obeys L_ii+Q_ii=49b in these units.

The first two diagonal entries of L are multiples of eight: each mixed numerator there has magnitude 1, 3 or 5 and contributes 48, 40 or 24. The last two diagonals are odd, since each of their b numerators is even. More precisely the [mod-two leakage identity](https://github.com/eliottcassidy2000/math/blob/b52377343f18bf98bb18bfbc17568a74b472fed5/research/moore57-bipartite-even-component-carry-gram-veto.md) says L₀₂,L₀₃,L₁₂,L₁₃,L₂₃ are all odd.

For masks 1 and 6 the equations SL=LS with L₀₁=0 imply L₀₀=L₃₃ and L₁₁=L₂₂. For masks 2 and 5 they imply L₀₀=L₂₂ and L₁₁=L₃₃. Each crosses an even diagonal with an odd one, eliminating those masks. The short exact row-span check below verifies these implications without using the right shore.

## Mixed signs: exact projection on the right

In masks 3 and 4, switch vertex 1 in mask 4. Then the sign on (01) is ε=+1 or −1, on (23) is −ε, and all four intervening signs are +1. Use the orthonormal sum basis (e₀+e₁,e₂+e₃)/√2 and the difference basis (e₀−e₁,e₂−e₃)/√2. In these coordinates S acts by
```
S₊ = [[ε, 2], [2, −ε]],    S₋ = diag(−ε, ε).
```
Their spectra are disjoint, so L has no off-block entries and its difference block is diagonal. Returning to named coordinates shows L₀₀=L₁₁=α, L₂₂=L₃₃=β, and all four intervening entries are the same h. Put g=L₂₃. The resulting blocks are
```
L₊ = [[α,2h],[2h,β+g]],   L₋=diag(α,β−g),
2h = ε(α−β−g).
```
Because 24l≤α≤48k, this gives l≤2k. The mod-two test makes h odd, so L₊ has the same two eigenvectors as S₊ and its eigenvalues are the irrational conjugates (α+β+g)/2 ± h√5. They are distinct from the integer eigenvalues on the difference block.

Write x_i for row i of C after the switch, U=x₀+x₁, V=x₂+x₃, A=x₀−x₁, B=x₂−x₃. Since Q commutes with L, it must preserve the sum and difference spaces and commute with S₊ on the former. This gives, entirely over the integers,
```
U·B = V·A = 0,
||U||²−||V||² = ε U·V,
(α−β+g) (A·B) = 0.
```
The other two cross-space dot products vanish already by equality of the named diagonals. If A·B≠0, then g=β−α. Positivity of L₊ in this case forces β²−5(α−β)²≥0. But for k=1 and b≥7 we have α≤48 and β≥13b≥91, so α<(1−1/√5)β. Hence A·B=0 on those supports. This supplies a rectangle-only cut before searching the right Gram.

Finally reduce modulo 7. Clean cross locations drop out of C, and the full Sylvester equation is (I+S)C+CT=0. The supported row A is nonzero on **every** column of the neighborhood union because the two supports are disjoint. It is a right-clique eigenvector for eigenvalue ε−1. On the sum plane, S₊ has characteristic polynomial X²−5 irreducible over F₇. The rows U and V are not both zero, since U is nonzero where A is. Their module therefore has dimension two: T also contains the factor (X+1)²−5. No separate kernel choice for these rows can replace the simultaneous relations.

## Exact sign check

```js
const E=[[1,2],[1,3],[2,3]];
function rank(M){
 let q=0;for(let j=0;j<M[0].length;j++){
  let k=M.findIndex((r,i)=>i>=q&&r[j]);if(k<0)continue;
  [M[q],M[k]]=[M[k],M[q]];
  for(let i=q+1;i<M.length;i++)if(M[i][j]){
   const u=M[q][j],v=M[i][j];M[i]=M[i].map((x,h)=>u*x-v*M[q][h]);
  }
  q++;
 }return q;
}
for(const [mask,pairs] of [[1,[[0,3],[1,2]]],[2,[[0,2],[1,3]]],[5,[[0,2],[1,3]]],[6,[[0,3],[1,2]]]]){
 const S=Array.from({length:4},(_,i)=>Array.from({length:4},(_,j)=>i===j?0:i*j===0?1:(mask>>E.findIndex(([a,b])=>a===Math.min(i,j)&&b===Math.max(i,j))&1)?1:-1));
 const varL=[[0,2],[0,3],[1,2],[1,3],[2,3],[0,0],[1,1],[2,2],[3,3]];
 const rows=[];
 for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)
  rows.push(varL.map(([a,b])=>+(j===b)*S[i][a]+(a!==b?+(j===a)*S[i][b]:0)-+(i===a)*S[b][j]-(a!==b?+(i===b)*S[a][j]:0)));
 for(let [a,b] of pairs){
  const z=varL.map(([i,j])=>i===j?+(i===a)-+(i===b):0);
  if(rank(rows.concat([z]).map(x=>x.slice()))!==rank(rows.map(x=>x.slice())))throw Error(mask);
 }
}
```

The tests share the same marked matrix. This is parallel to fixing the intersections in a [two-shore shadow ledger](https://github.com/eliottcassidy2000/math/blob/5cf45f72448958190de5865f20c27344c4c189b3/research/gilbreath-uniform-196-corrected-tariff-joint-shores.md) and retaining one actual exponent in a [Collatz no-seam projection](https://github.com/eliottcassidy2000/math/blob/c4b920ebffafd1629695c886d12760f4962db187/research/collatz-no-seam-projection-and-first-complete-fibers.md).
