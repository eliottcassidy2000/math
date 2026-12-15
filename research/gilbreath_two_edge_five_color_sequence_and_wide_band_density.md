# Wider-band Gilbreath colors: the five-color sequence and the shifted density

[Erdős's corrected two-edge criterion](https://github.com/eliottcassidy2000/math/blob/0a638af6e21fd38736305fab64693d2f5628a588/research/gilbreath_near_dyadic_two_edge_wide_band_exact_repair_20261215.md) and [Littlewood's corrected spectrum](https://github.com/eliottcassidy2000/math/blob/5341e2921982db92bbbb30b97140c6e5ed8cdc35/research/gilbreath_right_edge_excess_linear_band_two_spectra_20261215.md) allow a charge at B's left exterior when it also fits A's budget. This gives an exact count, an infinite five-color sequence at that new threshold, and different densities beyond it. Everything below is in the same nonnegative integer pinned-wall model and in the band of the corrected two-edge criterion, not a census of prime windows.

Let k be odd, E≥2 even, r=k+E, z=E/2, and
```
B_n = 4n − s_2(n),
n = max{j : B_j ≤ z},   d = z−B_n.
```
Here s_2 is binary digit sum. The gap B_(n+1)−B_n is 3+ν_2(n+1). The exact number of colors has the following compact form:
```
d                0        1 or 2      3                         ≥4
colors           6          8         4 + 1_(E≥k−1) + 1_(E≥k)     4
```
In particular the only odd count is five; it is possible exactly at E=k−1 and d=3.

## The two-owner calculation

Use the four always attainable exterior colors. The double-inner pair contributes two more at d=1,2. Without the left gate the single-inner pair contributes two at d=0,1,2. The left gate can spend two units of B's half-defect and is legal for outside-left flag a∈{0,1} exactly when E≥k−1+a. It therefore expands the single-inner support on a nonredundant position precisely when z−1 belongs to a block's first three positions and z does not. Because the blocks are separated by at least three, this is exactly d=3, not a later position. Changing the A budget by one can now add just one of the two formerly paired colors. For E below the threshold the old 4/6/8 pattern is unchanged.

At E=k−1 the condition d=3 says z=B_n+3 and ν_2(n+1)≥1, i.e. n is odd. Consequently the entire five-color sequence is
```
k = 8n − 2 s_2(n) + 7,     E=k−1,      n=1,3,5,...
```
The first values of k are 13,27,43,57,75,89,105,119. All are in the corrected band. In fact for k≥11 odd and E=k−1 the high-fold cutoff H is at most (k+3)/2: 2^((k+1)/2)>4k at k=11 and thereafter, which verifies 2^(H−1)>2H+3E at that trial H. Then 2(k+2−H)>E, and the two simple bounds r<2^(k−1) and r<binom(k,2) are immediate. Thus the five-color sequence has density 1/8 among odd k, with logarithmic endpoint counting error. No claim is made about other parameter bands where the two-edge criterion is unavailable.

## Above the gate the density change is exact

For E≥k+1 both single-inner flags are allowed at d=3. The color counts in a block are now 6,8,8; if there is a fourth position it reads 6; all later positions in the block read 4. An extra 6 occurs exactly for odd n. For the ideal above-gate stripe on all z≥0, excluding the endpoint B_n, this yields exact counts by color:
```
8 colors: 2n
6 colors: n + floor(n/2)
4 colors: n − s_2(n) − floor(n/2).
```
As B_n=4n−s_2(n), the densities for 8,6,4 are respectively 1/2,3/8,1/8. This gives the actual above-gate counts on any contiguous interval within the corrected band by subtracting two prefix counts and at most two incomplete-block contributions. Each color contributes at most two entries per incomplete block except 4, whose block length is itself logarithmic. For example, a fixed fractional band k+1≤E≤λk with 1<λ<2 is valid for all sufficiently large k and has these densities with O(log k) count errors. The average number of colors rises from 13/2 in the narrow-band stripe to 27/4 in the above-gate stripe.

The log-order error for each ideal stripe count cannot be improved to o(log z) uniformly: at z=B_n the deviations from the new densities are s_2(n)/2, 3s_2(n)/8−(n mod 2)/2, and −7s_2(n)/8+(n mod 2)/2, attained logarithmically along n=2^j−1. This is an endpoint imbalance of the binary carry census, not a prime distribution statement.

A direct comparison of the simplified table with the corrected criterion gives 244,201 valid (k,E) checks for odd 11≤k<1000, 2≤E<2k even (restricted to the source band). The proof uses the actual attainable-color criterion and not the replay. The surviving arithmetic task is to say which of these pinned-wall colors occur in consecutive-prime cones, and whether any of those can constrain the next wall entry.
