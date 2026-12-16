# The three Collatz digit clocks have an ordered slip lock

On a hypothetical nonrepeating signed Collatz orbit, compare each integer exponent in bases 2,3,6 with the exponent predicted by the orbit's limiting signed carry. This builds on the [three exact digit telescopes](https://github.com/eliottcassidy2000/math/blob/cc661791d63cc97f56a07030e4c8abaa5d9e5d58/research/collatz-three-exact-bounded-remainder-digit-clocks.md) and the [one-clock oriented swap law](https://github.com/eliottcassidy2000/math/blob/fdf5f6c4d57fe697593eedd680d35c7c67dfd57b/research/collatz-ternary-trits-are-mechanical-with-separated-oriented-swaps.md). When the remaining carry is small relative to a marked time window, all exponent slips there must pull back to **one and the same boundary**. Their base types can occur only in the order **2 → 6 → 3**, with types possibly absent. In sufficiently short high windows at most one base can slip.

## A common exponent frame

Use the full unhalved orbit x_j. Let a_j and h_j count odd steps and halvings through time j, and P_j=x_j 2^h_j/3^a_j. Passing between the full and shortcut clocks keeps the same signed carry, so the [uniform reciprocal budget](https://github.com/eliottcassidy2000/math/blob/8c26d80f2412daf1e3027027a91a7c2bf3589ae0/research/collatz-symmetric-log-barrier-removes-iterated-log-loss.md) gives P_j→P∞>0. Define Z_j=P∞·3^a_j/2^h_j. Then log(x_j/Z_j) has one fixed sign and its absolute value on a tail beginning at t is at most η_t=|log(P_t/P∞)|. If M_t is the smallest future height, η_t is O(M_t^(θ−1)/(log M_t)^(3/2)), θ=H₂(log₃2). The argument only needs the weaker reciprocal estimate with a square-root log denominator.

Call a state a slip in base B if floor(log_B x_j)≠floor(log_B Z_j). At a late slip the interval from x_j to Z_j contains a power B^k with k≥1. For a window starting at t, divide that power by the exact bare ratio 3^(a_j−a_t)/2^(h_j−h_t). Its logarithm lies in the same one-sided interval of length η_t next to log Z_t, for every slip in every base. The resulting boundary is a product of integer powers of 2 and 3. This includes binary and ternary exponents read only at their native sampled states, since those are subsets of the full orbit states.

## When the boundary must be unique

Write X=x_t and H for the full length of the time window. Since the magnitudes grow by at most a factor 4 per step, the two exponents of each pulled-back boundary have magnitude O(1+log X+H). The [linear-forms theorem of Matveev](https://doi.org/10.1070/IM2000v064n06ABEH000314) for the fixed rationals 2 and 3 implies that distinct such boundaries have logarithms separated by at least c(1+log X+H)^(−C), with effective absolute c,C>0. Hence if η_t is smaller than this quantity, the pulled-back boundary is unique. In particular this holds eventually for H≤(log X)^A and M_t≥X^δ, for any fixed A,δ>0. The statement is independent of the base-specific definitions of the reported digit bits.

## Transport of a coincident boundary

For slips at successive marked times, let u be the number of intervening odd moves and v the number of intervening halvings. Going forward takes a boundary with exponent vector (p,q) to (p−v,q+u) in coordinates (power of 2, power of 3). Base 2 boundaries have shape (k,0); base 6 have (k,k); base 3 have (0,k). Nonnegative u,v therefore permit only this cross-base order:
```
2^k → 6^l: (u,v)=(l,k−l), requiring k≥l; full lag k.
2^k → 3^l: (u,v)=(l,k);                    full lag k+l.
6^k → 3^l: (u,v)=(l−k,k), requiring l≥k; full lag l.
```
No reverse order is possible. Repeated base-2 slips in the window allow only halvings between them; repeated base-3 slips allow only odd moves between them (at most one full step, since an odd move lands even); two base-6 slips at different times are impossible. These are necessary conditions, not a guarantee that an allowed transport occurs.

For example, if H≤log X/(8 log 6), every relevant boundary exponent k is greater than H for sufficiently large X: the entire window stays above X/2^H, as each full step sends x to at least x/2, and the ideal/actual relative error tends to zero. Thus the cross-base lag table cannot be satisfied, so at most one base has any slip in the window when η_t meets the separation bound. An infinite nonrepeating orbit has infinitely many future-minimum states, where M_t=X, so it necessarily has infinitely many growing windows with that property. This is a temporal coupling of the three digit records, not multiplication of their marginal Benford rejection rates. It neither forces slips nor rules out escape.

## Archival transfers

The [affine-line torsion gluing atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/affine-line-torsion-gluing/README.md) suggested comparing in one named frame. Three separate prior mechanisms informed the test: [the joint Kummer and Newton-height obstruction](https://github.com/eliottcassidy2000/math/commit/c32339b42f1c827212b5e5b6be84154a300d83fd) suggested pulling marked quantities back before assessing a common loss; [the diagonal repair flag](https://github.com/eliottcassidy2000/math/commit/e45524cef202e15976d434365104f96dd7483cc5) suggested testing only the marked exceptional coordinates; and [the Fermat/Bott doubling clock](https://github.com/eliottcassidy2000/math/commit/8ee13e71f68aed5d2cf78c50dd4e42897061bfed) distinguishes a shared phase from the integral orientation. Here the signed exponent transport is explicit and does not require a joint statistical model.

The following elementary replay checks the transport table for exponents through 40. The asymptotic separation is the cited theorem, not inferred from bounded checks.

```js
const B=[[1,0],[1,1],[0,1]]; // order 2,6,3
let n=0,res=0;
for(let i=0;i<3;i++)for(let j=0;j<3;j++)for(let k=1;k<=40;k++)for(let l=1;l<=40;l++){
 const d=[l*B[j][0]-k*B[i][0],l*B[j][1]-k*B[i][1]];
 const v=-d[0],u=d[1];
 if(u<0||v<0||u+v===0)continue;
 if(i>j||i===j&&((i===0&&u!==0)||(i===1)||(i===2&&v!==0)))throw Error("order");
 if(i!==j&&u+v<Math.min(k,l))throw Error("lag");
 n++;if(i!==j)res++;
}
if(!n||!res)throw Error("empty");
console.log({n,res});
```
