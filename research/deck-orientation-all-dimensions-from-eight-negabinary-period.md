# From eight sheets onward, the Smith period has no initial scaling gaps

Use n for the number of sheets and d=n−1 for the number of relative bits. Let L be the lcm of the largest Smith factors of binary matrices of order d−1 (equivalently of the lower cube's affine bases), and let Δ be the largest affine basis determinant of the d-cube. The [general stock repair theorem](https://github.com/eliottcassidy2000/math/blob/fcd6a5779b424589d6792f234d79002a9fcc0719/research/ramanujan_deck_eight_sheet_exact_2520_and_uniform_quadratic_cutoff.md) proves L-divisibility is necessary and that a multiple of L works once it is at least Δ(Δ−1). Here we prove **L already beats that cutoff in every dimension n≥8**. The arithmetic input for arbitrarily large n is an explicit negabinary carry matrix, not an unproven claim about determinant spectra.

## Every positive k-digit negabinary integer is a cyclic Smith factor

For k≥2 use variables x_0,…,x_(k−1), z_0,…,z_(k−2), and h: there are 2k total. Use the following 2k binary linear relations, written as linear forms equal to zero:
```
h+x_0, h+z_0;
x_i+x_(i−1)+z_(i−1), z_i+x_(i−1)+z_(i−1)  for 1≤i≤k−2;
x_(k−1)+x_(k−2)+z_(k−2);
Σ b_i x_i, for b_i in {0,1}.
```
The first 2k−1 relations eliminate variables by unit coefficients, leaving x_i=z_i=(−2)^i x_0 wherever the corresponding variables exist. The final relation becomes q x_0, where q=Σ b_i(−2)^i. Hence for q>0 this binary matrix has cyclic Smith cokernel of order q (transpose does not change Smith factors). Identity blocks pad it to any larger order without changing q.

The k-digit sums fill an interval: adding the last digit translates the previous interval of length 2^(k−1) by plus or minus exactly that length. For k=2s+1, the upper endpoint is Q_s=(4^(s+1)−1)/3, by taking all even-position digits. Thus when d≥4s+3 the lower cube has enough room and L is divisible by lcm(1,…,Q_s).

## Compare its growth to the cutoff

The lcm through Q is divisible by every binomial coefficient at level Q. For each prime p, Legendre's formula bounds the valuation of a binomial by the number of powers of p not exceeding Q: each floor-difference term is at most one. The largest coefficient is at least 2^Q/(Q+1). Therefore log₂ L ≥ Q−log₂(Q+1).

For d≥15 let s=floor((d−3)/4), so s≥3 and d≤4s+6. Then Q_s≥85 and
```
log₂ L ≥ (3/4) Q_s = 4^s − 1/4.
```
Indeed log₂(Q+1)≤Q/4 for Q≥85. Hadamard's determinant bound on the associated sign matrix gives Δ²≤(d+1)^(d+1)/4^d. Since 4s+7≤2^(s+2), the logarithm of this bound is at most
```
(d+1)(s+2)−2d ≤ 4s²+7s+2.
```
For s=3 that number is 59, less than 4³−1/4. The quadratic grows by a factor less than four at each step for s≥3, so the strict inequality persists. This proves L>Δ² for all d≥15.

For d=9,…,14, the lower cube includes binary matrices of order eight. [Živković's classification, Table A.3](https://arxiv.org/pdf/math/0511636#page=35), also used in the [eight-through-ten-sheet calculation](https://github.com/eliottcassidy2000/math/blob/main/research/deck-orientation-exact-universal-scales-eight-through-ten-sheets.md), contains largest Smith factors 1 through 40 at order eight. Hence L≥2^40/41>2^34. The Hadamard square bound is at most 15^15/4^14<2^31. The remaining d=7,8 cases are the already established eight- and nine-sheet results. Explicitly, their periods are 2,520 and 12,252,240, above their respective cutoffs.

Consequently the universal stock-lattice scales are exactly all positive multiples of the lower-sheet Smith period for every n≥8, not merely eventually. The proof does not compute the numerical period at every n and is not an assertion of extra geometric sheets on the determinant cover.

## Transfer

Euler's [Fibonacci carry witnesses](https://github.com/eliottcassidy2000/math/blob/06fe4482a3b66af2286dcfbce9a5352d72c50f84/research/deck-orientation-arbitrary-exact-scaling-denominator.md) already grow individual forced denominators exponentially. What matters for eliminating early gaps is realizing a **whole interval** of denominators. The signed-radix step makes that interval without any negative entries in the constraint matrix.
