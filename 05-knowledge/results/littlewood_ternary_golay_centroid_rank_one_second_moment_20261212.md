# Ternary Golay centroid cells remember their coordinate line in rank one

2026-12-12. An algebraic counterpart to the [binary cell XOR](https://github.com/eliottcassidy2000/math/blob/569062322ad5207ceed6911ee9a9c004c216ef8b/05-knowledge/results/littlewood_golay_centroid_stabilizer_and_paley_tetrahedral_seams_20261212.md), and an independent, non-enumerative proof of the [ternary centroid stabilizer classification](https://github.com/eliottcassidy2000/math/commit/c275ecc75826257b8c213ef6e4a1d746eff3e265). Here the centroid averages the **positions** of the unique decoded support, independently of its signs.

Use the [cyclic ternary Golay chart](https://www.math.rwth-aachen.de/~Juergen.Mueller/preprints/jm107.pdf#page=103): s_i=β^i in F_(3^5), with i∈F11 and β of order 11; use any F3-basis for vectors. Let C_a be the set of nonzero syndromes decoded to supports of centroid a. Each C_a has 22 signed syndromes. Its first additive moment is zero by ± symmetry, but its second moment is exactly
```
sum_(x in C_a) x xᵀ = s_a s_aᵀ   over F3.
```
Thus the moment has rank one and intrinsically recovers the marked coordinate line. On the 11 projective syndromes of the cell, summing over one representative per antipodal pair instead gives −s_a s_aᵀ, also independent of representatives.

## Proof of the moment

The two signed singletons at a each contribute s_a s_aᵀ. Each centered pair {a−d,a+d} contributes all four sign combinations; the cross terms cancel, and the net coefficient of each of its two diagonal outer products is 4≡1. The five such pairs partition the ten other positions. So the signed second moment is sum_i s_i s_iᵀ plus s_a s_aᵀ.

To see that the unmarked sum vanishes, let T be multiplication by β. The sum is T⊗T-invariant. Over a splitting field, the five eigenvalues of T are β^(3^j), j=0,…,4. The exponents form the squares modulo 11, or the other coset if a different primitive root is used as reference; in either case the set is disjoint from its negative. Therefore no product of two eigenvalues is 1, so T⊗T has no invariant vectors. This gives the identity.

## Recovering the group without translation-count tables

A linear permutation of syndromes preserving the partition sends the marked lines to the corresponding marked lines, by congruence covariance of the moments. Write Ls_i=ε_i s_(π(i)), with ε_i∈{±1}. A two-point support retains two points under this action, so pair centroids force π to preserve midpoints, hence π(i)=ui+v.

A linear map fixing each individual marked line must be scalar. If both signs occur, the two groups of lines span disjoint eigenspaces. Every set of at most four coordinate vectors is independent (the Golay minimum distance is five). If the smaller sign group has at least two lines, the two eigenspaces therefore have total dimension at least six. If one sign group is a singleton, the other ten lines already span all five dimensions: their span contains the missing line by sum_i s_i=0. Both cases are contradictions.

Now T^(−u) L T L^(−1) fixes the marked lines, so it is scalar ±1. The conjugate of T has order 11, excluding −T^u. This also forces ε_(i+1)=ε_i, so all signs agree. Conjugacy of T and T^u requires u to be a power of 3 modulo 11 by their eigenvalues. Conversely multiplication by β, the F3-Frobenius, and global sign all preserve the centroid partition. They yield exactly C2 × (C11:C5). Individual coordinate signs are not symmetry parameters for gluing.

## Exact replay

Uses the cyclic polynomial X^5+X^4−X^3+X²−1. Enumerates the 243 syndromes and checks all 275 second-moment entries.

```js
const f=x=>((x%3)+3)%3;
const g=[2,0,1,2,1],s=[[1,0,0,0,0]];
for(let i=1;i<=11;i++){const u=s.at(-1);s.push(g.map((c,j)=>f((u[j-1]??0)-u[4]*c)))}
const key=x=>x.join("");
const seen=new Set(["00000"]),cells=Array.from({length:11},()=>[]);
for(let a=0;a<11;a++)for(const c of [1,2]){
 const x=s[a].map(t=>f(c*t));if(seen.has(key(x)))throw Error("singleton");seen.add(key(x));cells[a].push(x);
 for(let b=a+1;b<11;b++)for(const d of [1,2]){
   const y=x.map((t,j)=>f(t+d*s[b][j]));
   if(seen.has(key(y)))throw Error("pair");seen.add(key(y));cells[((a+b)*6)%11].push(y);
 }
}
if(seen.size!==243||key(s[11])!=="10000")throw Error("chart");
for(let a=0;a<11;a++){
 if(cells[a].length!==22)throw Error("size");
 for(let i=0;i<5;i++)for(let j=0;j<5;j++)
   if(f(cells[a].reduce((u,x)=>u+x[i]*x[j],0)-s[a][i]*s[a][j]))throw Error([a,i,j]);
}
console.log("243 syndromes and 275 moment entries checked");
```
