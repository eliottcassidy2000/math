# The 1024 crossing is isolated, and mixed comparisons give an exact perspective dimension

The [March binary/decimal crossing](https://github.com/eliottcassidy2000/math/commit/6f07ced26b535b89bf84ad7061e5125b256e4fb7) viewed 1024=1000+24 as the meeting of binary, decimal and factorial readings. The [five-vertex count](https://github.com/eliottcassidy2000/math/commit/ad21b2d13b10a215d0b1c8ff6a39dd76a048fe14) also identifies 24 as the marked regular orbit size 5!/5. The current diagonal family has a different, elementary uniqueness mechanism. It fits the [decimal complement work](https://github.com/eliottcassidy2000/math/commit/06decbb056fc2cff265ba0a9caa1ac9efd5671c1): divide off the shared power of two first, then bound the residual odd orbit in a narrow real interval.

## Exact positive-integer solutions, including the ±100 perturbations

For positive integers X,Y with positive base, the equation
  2^(3X+1) = (3X+b)^Y + 3·2^X
has **only (X,Y)=(3,3)** at b=1, and **no solutions** at b=101 or b=−99.

Let a=v₂(3X+b) and m=(3X+b)/2^a. The valuation is exact: after dividing by 2^X the residual 2^(2X+1)−3 is odd, so aY=X. Because b is odd, X is odd and both a and Y are odd. The odd-part equation is m^Y=2^(2X+1)−3. Its right side lies strictly between 2^(2X) and 2·2^(2X), hence m≥2^(2a)+1. Bernoulli's inequality gives
  m^Y / 2^(2X) ≥ (1+1/2^(2a))^Y ≥ 1+Y/2^(2a),
so Y<2^(2a), while 3aY+b ≥2^(3a)+2^a.

At b=1 these inequalities force 2^a<3a, hence a=1 or3. At a=1, Y<4 and the lower bound gives Y≥3, so Y=3 and m=5. At a=3, the lower bound gives Y≥58. A second Bernoulli term gives (1+1/64)^Y≥1+58/64+binom(58,2)/64²>2, contradiction. For b=101 or −99, a≥5 is impossible because (2^a−3a)2^(2a)+2^a+3a>101 already at 5 and increases thereafter. At a=1, Y=1 or3 gives no shifted solution (b=−99 makes the base nonpositive, while b=101 gives odd part 52 or55 before the valuation and size tests). At a=3, m≡5 mod8 by the odd-part equation and odd Y. Thus 9Y+b≡40 mod64. With 0<Y<64 this forces Y=43 for 101, or Y=51 for −99; the resulting m values 61 and45 are both below 65.

For the variation (kX+b)^Y with leading 2^(kX+1) and an odd correction C2^X, the same argument applies whenever C<2^((k−1)X): aY=X, m≥2^((k−1)a)+1, Y<2^((k−1)a), and kaY+b≥2^(ka)+2^a. Hence a is bounded at fixed k,b, uniformly in C within this half-clock window. Outside the window X≤log₂(C)/(k−1), so any fixed C gives a finite exact problem. At k=3,b=1 the sharper calculation above proves that the **only** positive odd correction within the half-clock window is the original X=3,Y=3,C=3. Every other positive odd correction is larger than 2^(2X). The gap is a quantitative valuation/size result, not just isolation of one named equality.

A Golay-compatible decimal residue falls out too: for any integer D,
  2047 | (2D³+47) iff D≡10 mod2047.
Indeed D=10 works, and cubing is bijective modulo each of 23 and89 (both 2 mod3), the prime factors of 2^11−1. So cube variations with the same added 24 retain both residues only on one CRT rail. This is exact but does not identify the Golay syndrome multiplication with ordinary decimal multiplication.

## Strip away the frame: exact mixed rank, not just a rank-two estimate

For a cross-wing matrix A over any field, allow row and column offsets r_i+c_j (cut switches are the F₂ case). Mark one row i0 and one column j0 and take mixed differences
  Q_ij=A_ij−A_i,j0−A_i0,j+A_i0,j0
on the remaining indices. Then the **minimum rank over all such offsets is exactly rank Q**. The mixed differencing maps factor through every offset representative, proving the lower bound. Subtract the marked row and column to force both zero and realize the bound. A sequence of any number of reanchorings is still just one row-plus-column rephasing; it cannot gradually spend the mixed rank.

For an n×n half-graph (ones at i≤j), choose first row and column. The reduced matrix is the same upper staircase of order n−1, so minimum rank is exactly n−1 over every field. The old rank-two bound only guaranteed n−2. Hence none of the Paley tetrahedral frame changes remove the unbounded interface rank if such a staircase is present in the ordinal wings; the presence itself is not established here.

The same law is literal for the continuous kernel K(x,y)=exp(−|x−y|/2). For n distinct points its sample matrix is the Gram of f_x(t)=exp(−(t−x)/2)1_(t≥x), which are independent by their nested onsets. Mixed differences at one base point are the Gram of their n−1 independent differences f_x−f_base. Thus the matrix again has exactly n−1 unavoidable mixed dimensions under frame offsets. This separates an actual discrete/continuous identity from an analogy: the projection by relational second differences is the same on both sides. It is not yet an absolute-shtuka positivity or height theorem.
