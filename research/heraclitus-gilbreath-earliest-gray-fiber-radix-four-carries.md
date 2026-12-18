# The earliest even Gray-collar hits form a radix-four Cantor family

The [even Gray-collar first-zero theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/68206ccf811006fe2a058cdddf4cc2c7f195356d/abstract-concepts/gilbreath-gray-even-order-earliest-zero-exact-fiber.md) gives the exact recursive address set for first zero at depth r+1, for even r. Taking r=2m, the recurrence can be unwound with no residual restriction:
```
A_m = { 4^m + Σ_(j=0)^(m−1) ε_j 4^j : ε_j∈{−1,1} }.
```
Indeed the positive distances are 4^(m−1) plus all independent signed lower terms, by induction; taking both signs around the center frees the highest digit as well. Thus this first-hit family is a translate and double of the ordinary digits {0,1} in base four. This describes the wheel model; it is not a statement about which words are actual consecutive-prime windows.

## Phase recovery and the limiting set

Reading a surviving address mod 4^d with 0≤d≤m returns exactly its d low signed digits. The lower part of the difference of two such words has magnitude at most 2(4^d−1)/3<4^d, so equality of residues means equality of low parts. These parts are unique because their highest differing digit outweighs all smaller terms. Every residue has exactly 2^(m−d) lifts within the survivor family. The rescaled addresses x/4^m converge in Hausdorff distance to 2/3 plus the radix-four Cantor set with digits {0,2}; their uniform counting laws converge to the fair self-similar measure. This set has dimension 1/2: the length-four contraction produces two disjoint branches, the formal covers give the upper bound, and an interval on the scale 4^−d hits at most a bounded number of level-d cylinders of mass 2^−d.

## The first additive carry is exactly at order four

Let E_k(m) count ordered equality of two k-term sums of addresses. Translates and common scaling cancel, so use the 0/1 base-four digits. The difference of the two k-term digit sums is d with multiplicity binom(2k,k+d), by Vandermonde (or expanding z^(−k)(1+z)^(2k)). Track a signed carry c, initially and finally zero, with new carry c'=(c+d)/4 whenever divisible. This is an exact finite transfer:
```
E_k(m) = (T_k^m)_(0,0),
T_k(c,c') = binom(2k,k+4c'−c),    |c|,|c'|≤floor(k/3).
```
Use zero for binomial arguments outside range. The state bound follows inductively from |d|≤k; the terminal zero condition telescopes to equality of the original sums. For k≤3, no nonzero carry is reachable from zero, giving E_k(m)=binom(2k,k)^m. For k=4 the two nonzero states ±1 are mirror-symmetric, and merging them while retaining multiplicity gives
```
T = [[70,2],[56,8]],     E_4(0)=1, E_4(1)=70,
E_4(m+2) = 78 E_4(m+1) − 448 E_4(m).
```
Thus already at two digits the answer is 5,012 rather than 4,900. The exponential growth base is 39+√1073 (1073=29·37). The same number counts the eighth Fourier moment of the unnormalized address exponential sum, by integrating frequencies over one period. In this case the gap between low-order carry-free samples and a higher-order moment is a literal digit carry, not a loss of primality information.

For an independent replay at m≤7, convolve the four-term sum distributions using the digit coefficients (1,4,6,4,1) at strides 4^j and sum the squares of the resulting counts. The successive values from m=0 are 1, 70, 5012, 359576, 25801552, 1851431008, 132852523328, and 9533055728000. This extends the exact even earliest-hit family, not the unresolved first-zero distribution at general odd order.
