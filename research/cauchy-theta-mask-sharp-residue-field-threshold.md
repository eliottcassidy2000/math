# Parallel paths beyond cactus masks: sharp residue-field thresholds

[Gauss's cactus theorem](https://github.com/eliottcassidy2000/math/blob/13493b96ffaef1cb60b4adc7f65e15b6408f2b9e/research/gauss-masked-pullback-cactus-three-residues.md) keeps all square minor valuations simultaneously at their minimum matching prediction. Here the bipartite mask consists exactly of k internally disjoint paths between the same two endpoints (no extra chords). It is the first overlapping-cycle family and admits two very different exact answers.

Let the residue field have q=p^f elements. If all entry floors are zero, one assignment of leading units realizes every square minor having a matching if and only if:
* **Even paths (same-shore endpoints):** k≤q−1.
* **Odd paths of length at least three (opposite-shore endpoints):** k≤f(p−1).

Both inequalities are sufficient for arbitrary entry valuation floors, not just zero floors. Sharpness is for the zero-floor mask; unequal floors can remove ties and lower the requirement. For the ordinary three-path theta this means smallest residue field size **4** for the even model and **5** for the odd model. In the odd model neither F₄ nor F₃ can serve even though pairwise noncancellation is possible over each of them.

## How minors see the path marks

Order edges along each path u→v and let w_i be the ratio of the products of leading residues on odd versus even numbered edges. If the path length is 2ℓ_i or 2ℓ_i+1, put z_i=(−1)^ℓ_i w_i. All z_i may be chosen independently: change the leading unit at the first edge of each path while leaving the remaining units fixed. Any proper fragment of a path is acyclic. In a minor with a matching, any two matchings differ by alternating cycles, each of which uses both endpoints and two **full** paths. Thus a difference can contain at most one cycle, and fragments contribute the same factors in every matching.

For even full paths, the interior has one more vertex on the opposite shore than on the endpoints' shore. Every full path must use exactly one endpoint to balance its own internal vertices. Hence a matchable square minor contains no more than two full paths. If there are two alternative matchings, their leading terms, after a common unit factor, are z_i−z_j. Indeed the relative determinant sign for their cycle of length 2(ℓ_i+ℓ_j) is (−1)^(ℓ_i+ℓ_j−1), and their product ratio is w_i/w_j or its inverse. If both terms tie in valuation, unequal marks stop cancellation. With zero floors, the union of any two full paths is a square submask and forces precisely this inequality. Pairwise distinction of k nonzero marks is therefore necessary and sufficient.

For odd full paths, the interior is balanced. In any matching a full path uses both endpoints or neither. If some matching has both endpoints on one full path, the only alternatives use some other full path to hold both endpoints; all other full paths match their interiors. If the endpoints are matched by fragments instead, no alternating cycle is available to the original matching, so that matching is unique. When there is a choice, the terms after dividing by their shared interior products and signs are the marks z_i for the candidate full paths. The relative sign between two is (−1)^(ℓ_i+ℓ_j) from their cycle of length 2(ℓ_i+ℓ_j+1), which agrees with this normalization. With unequal floors only the lowest-valuation candidates contribute; their set is some nonempty subset. With zero floors the union of any nonempty subset of full paths is balanced and has exactly that subset of available choices. The minimum length hypothesis ensures no omitted path leaves an extra direct arc between the retained endpoints. Thus the exact condition is that **every nonempty subset of marks has nonzero additive sum**.

## Arbitrary floors: only equal-difference classes interact

The thresholds actually extend exactly to nonzero floors by taking the *largest class* instead of k. For each full path put Δ_i equal to the sum of the odd-edge floors minus the sum of the even-edge floors, in the common orientation u→v. On an even pair the matchings tie iff Δ_i=Δ_j. On an odd collection, the valuation of each matching is a common interior sum plus Δ_i; precisely the minimum-Δ members of that selected collection tie. Thus in the even model choose distinct marks within each equal-Δ class; in the odd model use a zero-sum-free sequence within each class. Marks may be reused across classes. Necessity holds by selecting any pair in an even class or any nonempty subset inside an odd class. This is the parallel-path analogue of [Gauss's floor-difference slope classes](https://github.com/eliottcassidy2000/math/blob/27281ce5f6ea6e5c3dd1a936ef3e457a386fe69b/research/gauss-two-row-pullback-valued-slope-classes.md); on the odd side the invariant is an additive sequence rather than a set of distinct slopes.

## The odd bound, directly

Use a basis of F_q over F_p and repeat each basis vector at most p−1 times. These f(p−1) marks have no nonempty zero-sum subset. Conversely, work in the group algebra F_p[(F_q,+)] with basis symbols X^z. For a vector-space basis e_1,…,e_f set y_i=1−X^(e_i). Then y_i^p=0, and every 1−X^z is in the ideal generated by the y_i. Any product of more than f(p−1) such factors is zero because every monomial of that total degree has some exponent at least p. If the marks have no nonempty zero-sum subset, the coefficient of X^0 in the product ∏(1−X^(z_i)) is 1, from the empty subset alone. Contradiction. This proves the bound without relying on a classification of zeros of determinants.

The parity distinction compares exactly what two graph models retain: same-shore endpoints impose pairwise distinction, while opposite-shore endpoints can add an entire subset of path marks in one minor. This is an ordinary local matching/minor theorem, not Frobenius descent.

## Replay

Checks all matchable minors by direct determinants on 748 standard path assignments over F₂,F₃,F₅, with up to four branches, using length two in the even model and length three in the odd one.
```js
function verify(){
 function det(A,p){
  if(!A.length)return 1;let n=A.length,sum=0;
  for(let j=0;j<n;j++)if(A[0][j])sum+=(-1)**j*A[0][j]*det(A.slice(1).map(w=>w.filter((_,i)=>i!==j)),p);
  return ((sum%p)+p)%p;
 }
 function matching(A){
  return !A.length||A[0].some((x,j)=>x&&matching(A.slice(1).map(w=>w.filter((_,i)=>i!==j))));
 }
 function allMinors(A,p){
  for(let i=1;i<1<<A.length;i++)for(let j=1;j<1<<A[0].length;j++){
   const V=A.filter((_,k)=>i>>k&1).map(w=>w.filter((_,k)=>j>>k&1));
   if(V.length===V[0].length&&matching(V)&&det(V,p)===0)return false;
  }
  return true;
 }
 let checks=0;
 for(const p of [2,3,5])for(let k=1;k<=4;k++)for(let n=0;n<(p-1)**k;n++){
  const z=Array.from({length:k},(_,i)=>1+Math.floor(n/(p-1)**i)%(p-1));
  const A=[[0,...z],...z.map((_,i)=>[1,...z.map((_,j)=>+(i===j))])],B=[z,z.map(()=>1)];
  let subset=true;for(let S=1;S<1<<k;S++)if(z.reduce((a,x,j)=>a+x*(S>>j&1),0)%p===0)subset=false;
  if(allMinors(A,p)!==subset||allMinors(B,p)!==(new Set(z).size===k))throw Error([p,z]);
  checks+=2;
 }
 return checks;
}
console.log(verify());
```
