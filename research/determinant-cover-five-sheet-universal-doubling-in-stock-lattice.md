# Doubling repairs every five-sheet orientation request in the stock lattice

In the five-sheet **model**, let v_r=(1,r) for the sixteen four-bit relative words. Give each word a nonnegative integer capacity n_r, and write Λ for the integer span of columns with n_r>0. For any target b∈Λ, if the bounded system Σ v_r x_r=b, 0≤x_r≤n_r is fractionally feasible, then the doubled system with target 2b and capacities 2n has an integer solution. The factor two is sharp by the [six-word full-lattice hole](https://github.com/eliottcassidy2000/math/blob/c6027b40fe414537bfd6516507d79228665b38d6/research/determinant-cover-five-sheet-genuine-positive-orientation-hole.md). In contrast, without the condition b∈Λ the **universal multiplier is six**.

This is the final deck-orientation stage of the [Ferrers row packing](https://github.com/eliottcassidy2000/math/blob/6c569d480e32ede605b5a9c7299aa427931da771/research/determinant-cover-positive-packing-with-self-node-visits.md). Doubling stocks and totals is not a claim about adding one new word to an unchanged stock, nor about more coordinate sheets on the sextic.

## One correction suffices after doubling

Take a vertex x of the fractional box section. The columns at non-bound variables are independent, since a dependence would give a perturbation in both directions. Extend them to a five-column basis B of the full matrix, even if some added columns have zero capacity. Nonbasis variables are at integer bounds. Let b' be the residual after subtracting these nonbasis terms. Its basis coordinates are x_B=B⁻¹b'. Columns can be viewed as rows for the determinant replay below.

The census proves two claims about cube bases:
1. Their absolute nonsingular determinants are 1, 2 or 3.
2. In a determinant-three basis, every cube column outside BZ⁵ has all five Cramer numerators nonzero modulo 3, with absolute values at most 2.

For determinant 1 there is nothing to do; for determinant 2, 2x is integral. For determinant 3, if x_B is not already integral, its fractional numerator modulo 3 is a nonzero element of the cyclic quotient Z⁵/BZ⁵. Any outside cube column generates that quotient, and by claim 2 its numerator vector has no zero coordinate mod 3. Consequently every basis variable of x_B has a fractional part 1/3 or 2/3. In particular no zero-capacity or bound variable is in this B.

Because b∈Λ, at least one positive-capacity stock column v is outside BZ⁵: otherwise b and b' would belong to BZ⁵. This column is nonbasic, so 2x_v is either 0 or 2n_v. Move it inward by k=1 or 2 in the unique direction from its bound, choosing k so that the modified residual 2b'∓kv lands in BZ⁵. Such k exists because v generates the nontrivial quotient; capacity permits either k. Now solve on the five basis coordinates. Each of the resulting integers differs from its old doubled value by at most 4/3. Each old doubled value is at least 2/3 from either bound. The new integer therefore lies strictly between −1 and 2n_i+1, so it remains within the original doubled bounds. This proves the doubling statement even without the stronger full-lattice hypothesis.

## Sharpness and the unrestricted multiplier

The six-word example cited above makes factor one impossible even when Λ=Z⁵. For arbitrary integral targets b, scaling by six clears every fractional box-vertex by claim 1. Divisibility by both two and three is necessary for a uniform multiplier. For two, use the embedded parity tetrahedron 0000,1100,1010,0110 with unit capacities, total flips 2 and marginals (1,1,1,0); its unique fractional solution is 1/2 on all four words. For three, take 0000 and the four weight-three words with unit capacities, total flips 2 and marginals (1,1,1,1); its unique solution has coefficient 2/3 at zero and 1/3 elsewhere. These are lattice obstructions in their respective supports, so neither contradicts the doubling theorem.

## Exact census

There are 1,360 singular five-subsets, 2,672 bases of determinant magnitude 1, 320 of magnitude 2, and 16 of magnitude 3. The 176 determinant-three outside-column tests have no zero numerator mod 3 and maximum absolute numerator 2.

```js
const V=Array.from({length:16},(_,i)=>[1,...Array.from({length:4},(_,j)=>i>>j&1)]);
const det=M=>M.length===1?M[0][0]:M[0].reduce((n,z,j)=>n+(-1)**j*z*det(M.slice(1).map(r=>r.filter((_,k)=>j!==k))),0);
const count=[0,0,0,0], stats={outside:0,maxNumerator:0,badZero:0};
function go(J,i){if(J.length<5){for(let j=i;j<16;j++)go([...J,j],j+1);return;}
 const B=J.map(j=>V[j]),d=Math.abs(det(B));if(d>3)throw Error("det");count[d]++;
 if(d!==3)return;
 for(let j=0;j<16;j++){
  const N=B.map((_,k)=>det(B.map((s,h)=>h===k?V[j]:s)));
  if(Math.max(...N.map(Math.abs))>3)throw Error("Cramer");
  if(N.some(x=>x%3)){
   stats.outside++;stats.maxNumerator=Math.max(stats.maxNumerator,...N.map(Math.abs));
   if(N.some(x=>x%3===0))stats.badZero++;
  }
 }
}
go([],0);
if(count.join()!=="1360,2672,320,16"||stats.badZero||stats.maxNumerator!==2)throw Error(JSON.stringify({count,stats}));
```
