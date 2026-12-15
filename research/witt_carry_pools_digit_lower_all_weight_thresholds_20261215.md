# Named carry reads are optimal at every weight threshold on a digit-lower law

This strengthens the [coupled zero-event theorem](https://github.com/eliottcassidy2000/math/blob/dc7403ae21a7630bb9a2a4cdfed2184f9dfddd8b/research/witt_carry_pools_digit_lower_coupled_slices_20261215.md). Let X take values in F_p^D, with digits represented as 0,…,p−1, and suppose its point masses do not increase when any digit increases. For any field-linear L:F_p^D→F_p^r of full row rank r, take any independent set P of r columns. Then simultaneously for every threshold t,
```
Pr[sum of the canonical digits of L X ≤ t]
  ≤ Pr[sum_(i in P) X_i ≤ t].
```
For p=2 this compares all Hamming thresholds, not only the all-zero event. No independence assumption. A single pivot bank works for every t of this comparison, though the best coordinate bank among different P may depend on t. This is a result for r independent pooled symbols, not a claim about redundant returned-symbol codes or that the Lean comparison allows combining its named reads.

## The exact injection

Fix the nonpivot digits. On the pivot cube the pooled output is an invertible affine map A. Put B_t={x∈{0,…,p−1}^r: sum x_i≤t}. There is a bijection from A^(-1)B_t to B_t in which every matched output index α satisfies α≤x coordinatewise on its input x.

Proof: let V_t be the functions on the cube represented by polynomials of total degree ≤t. It has basis ∏ binom(X_i,α_i), α∈B_t. Indeed affine substitution does not increase degree, and reducing X_i^p=X_i does not increase it either. The falling-factorial polynomials for exponents <p span the same degree space as the reduced monomials. Evaluation on B_t is invertible: ordering by increasing digit sum gives a triangular matrix with diagonal 1 because binom(x_i,α_i) is zero for α_i>x_i. Affine substitution and its inverse preserve V_t, hence evaluation on A^(-1)B_t is invertible too. Any nonzero term in this determinant provides the required matching: a matched factor can be nonzero only if α≤x. Holding nonpivot digits fixed, replacing x by α cannot lower mass. Sum across the matching and then across the fibers.

This is a **digit-sum** result over a general prime field, not an ordinary Hamming-ball result for a ternary alphabet. For example a ternary affine image of the radius-one Hamming cross can cover the whole lower square {0,1}²: use the two diagonals of the square, which meet at (2,2) mod 3. The untransformed Hamming cross covers only three of its four points. In the binary case the two weights coincide.

## Equality in the strictly decreasing case

If every strictly smaller cube point has strictly greater mass and the law has full support, equality at t=0 forces L to have zero nonpivot columns: in each fiber the unique pooled zero must already be at zero pivots. Equality also at t=1 then forces A to permute the unit vectors, since the matching must pair each point with itself. Thus equality at both thresholds is possible only for a named pivot bank up to permutation, and such banks attain equality at all thresholds. This last statement concerns a strictly decreasing law, not the equality structure for flat or coupled restrictions in general.

Checked the existence of the coordinatewise matching for **115,630** affine-map/threshold cases, using bipartite matching independently of the evaluation argument. The proof applies to arbitrary antitone weights and can test more than the zero event in the [released measured-shear model](https://github.com/eliottcassidy2000/translations/blob/715a0f260e2471a9a84559c5fc40e2cd00c24e8a/absolute-shtuka/released-measured-shear-and-canonical-carry.md), but the law after a new restriction must still be proved antitone.

## Archive routes

The [dyadic tensor comparison bank](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/dyadic-staircase-comparison-bank-tensor-code.md), [Rule 90 frame count](https://github.com/eliottcassidy2000/numerology/blob/main/153/rule90-frame-pairs-and-three-scc-tilings.md), [marked carry translation](https://github.com/eliottcassidy2000/translations/blob/main/absolute-shtuka/released-measured-shear-and-canonical-carry.md), and [reconstruction frontier](https://github.com/eliottcassidy2000/each-problem/blob/main/problems/gauss-frontier.ndjson) led to retaining the whole weight filtration. The adjacent first-return cancellation lane follows the [marked-read atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/2026-12-12-shannon-marked-reads-and-common-witnesses.md), [weighted staircase translation](https://github.com/eliottcassidy2000/translations/blob/main/absolute-shtuka/weighted-elimination-marked-staircase.md), [cap-four archive match](https://github.com/eliottcassidy2000/numerology/blob/main/4/1797257298-reversal-window-and-cap-four-clock.md), and [marked norm-gluing question](https://github.com/eliottcassidy2000/each-problem/blob/main/absolute-shtuka/mixed-precision-unipotent-norm-gluing.md). The [first-return matching calculation](https://github.com/eliottcassidy2000/absolute-shtuka/blob/63c1438ffed6321043c722941ee4dc3032d86239/notes/project11-first-return-box-mixed-characteristic-matching-cost.md) and this theorem focus on different cancellations: fixed signed coefficients versus distribution of allowed addresses.

## Replay
```js
function dig(q,r,n){return Array.from({length:r},()=>{const a=n%q;n=(n-a)/q;return a;});}
const sum=a=>a.reduce((s,t)=>s+t,0);
let checks=0;
for(const [q,r] of [[2,1],[2,2],[2,3],[3,1],[3,2],[5,2]]){
 const U=Array.from({length:q**r},(_,n)=>dig(q,r,n));
 for(let a=0;a<q**(r*r);a++){
   const flat=dig(q,r*r,a),map=U.map(x=>Array.from({length:r},(_,i)=>x.reduce((s,y,j)=>s+y*flat[i*r+j],0)%q));
   if(new Set(map.map(x=>x.join(','))).size!==U.length)continue;
   for(const b of U)for(let t=0;t<=r*(q-1);t++){
     const A=U.filter((_,i)=>sum(map[i].map((y,j)=>(y+b[j])%q))<=t), B=U.filter(x=>sum(x)<=t);
     const match=Array(B.length).fill(-1);
     function aug(i,seen){for(let j=0;j<B.length;j++)if(!seen[j]&&B[j].every((v,s)=>v<=A[i][s])){
       seen[j]=1;if(match[j]<0||aug(match[j],seen)){match[j]=i;return true;}
     }return false;}
     if(A.length!==B.length||!A.every((_,i)=>aug(i,[])))throw Error('no matching');
     checks++;
   }
 }
}
console.log({checks});
```
