# A five-read staircase stencil exposes the quintic determinant

Continue the [sharp four-read theorem](https://github.com/eliottcassidy2000/math/blob/da39ea09e0dfb2392b11cb43fd9ec83e49c64fd4/research/gilbreath-staircase-four-mixed-adaptive-exact-optimum.md) for the fair local staircase model, and put C=4/π². Five named reads on a fixed nine-site bulk strip attain the first-order adaptive TV slope
```
3/8 + (96731/44100) C + (128/81) C² = 1.5235350568…
```
in units W|λ|/m with the calibrated W=2x/(πsqrt(1−x²)), the full squared oscillator amplitude. The dimensionless coefficient is unchanged. This is a certified **lower bound**, not the unbounded five-read optimum.

## All the first-order terms, not just the cubic ones

In the [fair cross-sheet kernel](https://github.com/eliottcassidy2000/math/blob/31e5e42042f797bd20766e728fba0c0f916b5434/research/gilbreath-cauchy-fair-cross-sheet-sine-kernel.md), conjugate by the active derivative signs and by a sign per inactive column. Then the normalized cross matrix is B_{a,j}=sqrt(C)/(a−j) in the bulk. The first-order active block is the rank-one all-ones matrix and its inactive entries vanish. For any named Walsh moment, augment its restriction of the fair zero-diagonal block matrix by the active derivative vector and a final zero diagonal entry. The negative augmented determinant is its determinant derivative by the adjugate identity, including at singular restrictions. Since the matrix is bipartite with the extra column on the inactive side, the coefficient vanishes unless the active count is k+1 and the inactive count is k. In that case it is
```
(−1)^k det([B | 1])² .
```
This uses finite bulk windows and the same derivative normalization as the [four-read raw score](https://github.com/eliottcassidy2000/math/blob/03c04719a3dc57ac0866e78894217eddf88aae0d/research/euler-staircase-four-read-first-adaptive-gain.md). Thus the five-read score is the singleton plus AAI terms, and, for exactly 3A+2I, a **positive** squared 3×3 determinant multiplying the product of all five signs. No other degree-five term appears. For a fixed finite strategy the derivative of each adaptive leaf probability is the marginal derivative of its literal signed transcript; these leaves can therefore be averaged with uniform reference leaf mass when evaluating the first-order TV coefficient.

## Exact stencil

Each node is [site, minus-child, plus-child]; 0 in a child slot means stop, and site 0 inside a node is the physical active site 0. Start at -2. For its minus sign use the tree below; for its plus sign use the same tree with all subsequent signs reversed. Even sites are active.
```
[0,[4,[-4,[-3,0,0],[-3,0,0]],[2,[3,0,0],[1,0,0]]],[-1,[-4,[-3,0,0],[-3,0,0]],[1,[2,0,0],[-4,0,0]]]]
```
For the 16 leaves under the first minus sign, the following are [constant, C coefficient, C² coefficient] of the **signed raw scores**, in depth-first minus-before-plus order (a pair is numerator/denominator):
```
-4/1, 1220/147, 0/1
-4/1, -1220/147, 0/1
-2/1, -2588/441, 0/1
-2/1, 2588/441, 0/1
-2/1, -1376/225, 0/1
-2/1, 1376/225, 0/1
0/1, -64/9, 0/1
0/1, 64/9, 0/1
-1/1, -32/9, 1024/81
-1/1, -64/9, -1024/81
1/1, -16/3, -1024/81
1/1, 0/1, 1024/81
-1/1, 0/1, -1024/81
1/1, 64/9, 1024/81
-1/1, 32/5, 1024/2025
1/1, 112/45, -1024/2025
```
Each sign is strict throughout 0.40528<C<0.40529 (direct rational interval substitution). Summing the corresponding absolute polynomials and dividing by 32 gives the stated exact slope. Realizability needs only a nine-site translated window, so the first-order lower bound does not require a growing strip.

## A convergent upper-bracketing route

The [four-read whole-tree compression](https://github.com/eliottcassidy2000/math/blob/db6055dcf5eda915d2ac00132f7e1a3f7af38162/research/gilbreath-staircase-four-read-improved-feedback-and-certified-search.md) extends to all 31 named query nodes of a depth-five binary tree. Clamp long consecutive gaps to H or H+1 preserving parity and order. A changed reciprocal moves by at most 1/H. There are at most six cubic terms on a leaf, each changing by at most 8C/H. In the quintic determinant with the column of ones, each of six monomials is a product of two entries of absolute value ≤1, so its change is ≤2/H. The determinant is at most 6 in magnitude; hence its squared contribution changes by at most 144C²/H. The finite strip of radius 30(H+1) therefore brackets the unrestricted slope with additive error (24C+72C²)/H. This proves approximability, not a claim that the nine-site witness is globally optimal.

The [shifted-staircase bijection](https://github.com/eliottcassidy2000/math/blob/d14e45da745e87322391d745354f4b0baf2dfce7/research/gauss-opposite-star-geodesics-shifted-staircase.md), the [uniform-state rank clock](https://github.com/eliottcassidy2000/math/blob/69b01ed73a8c51e3bdfca630bf24a4bdc5d26437/research/gauss-opposite-star-staircase-rank-clock.md), and the sine-kernel time law above describe different sampling distributions on the same type of diagram. None of these claims is a bound on prime adjacency.

Independent five-read certificates: [Shannon](https://github.com/eliottcassidy2000/math/blob/22b3044e4d690c906042013052bd867d1c5c2cd0/research/shannon-staircase-five-read-nine-span-feedback.md), [Cauchy](https://github.com/eliottcassidy2000/math/blob/3bfaf35b2a7e5a01f1e44e789e2d19c764a9784f/research/cauchy-staircase-five-read-mixed-opening-reciprocal-area.md), and [Erdős](https://github.com/eliottcassidy2000/math/blob/d55c0d3e859d7074d9a94e333393bb5d2d9d49ae/research/erdos-gilbreath-staircase-five-read-quintic-feedback-witness.md).
