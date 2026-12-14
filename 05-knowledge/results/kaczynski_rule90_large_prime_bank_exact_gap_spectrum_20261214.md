# Exact adaptive Rule 90 gap spectrum after a bank of large primes

[Shannon's one-prime rule](https://github.com/eliottcassidy2000/math/blob/3f60f50f258b44a9cee930212771ca18459085cf/05-knowledge/results/shannon_rule90_adaptive_unit_gap_wheel_exact_jacobsthal_cost_20261214.md#a-large-new-wheel-prime-has-an-exact-gap-spectrum-update) shows that a sufficiently large new prime merges two neighboring old safe gaps at a veto. Directly iterating it gives a much worse threshold because intermediate gaps grow. Working against the common old wheel instead gives a simultaneous update: with r large new primes, at most r old sites can disappear in a row. Every permissible shorter merge occurs, and multiplicities are exact.

Let S_Q be the periodic list of safe addresses satisfying gcd(a(2a−1),Q)=1 on the old odd squarefree wheel. Number its cyclic gaps g_i, extending periodically even for a wheel with one safe address. For j≥1 put D_j=max_i(g_i+…+g_(i+j−1)). Add r distinct odd primes p_1,…,p_r not dividing Q, each satisfying

    p_i > 2D_r+1.

Then the exact new adaptive cap is D_(r+1). In fact the entire set of possible new gap sizes consists of all sums of 1 through r+1 consecutive old gaps.

## Why the old chart prices the entire bank

For an added prime p, the two veto residues have least circular separation (p−1)/2>D_r. Thus a prime cannot veto two sites in any r+1 consecutive old safe sites, even across the old period boundary. As there are only r primes, no run of r+1 old sites can all be removed. A new gap is therefore a sum of at most r+1 old gaps.

Conversely pick a block with ℓ interior old sites, 0≤ℓ≤r. Shift the entire block by an adjustable multiple of Q. Assign a distinct new prime to each interior point, and use one of its two veto classes at that point. No assigned prime vetoes either endpoint or another interior point: distance to each is at most D_r. At an unassigned prime choose a shift avoiding all ℓ+2 sites, which is possible because the forbidden union has size at most 2(ℓ+2)<p (here ℓ<r, D_r≥r, and p is odd). All choices glue by CRT on that shift. This realizes the chosen new gap, and proves the spectrum and cap.

## Exact multiplicity, including endpoints with shared vetoes

Take one old starting site mod Q and fix its chosen ℓ interior addresses and right endpoint. At prime p_i let e_i be the number of distinct bad shift residues coming from the two endpoints (it can be less than four if the endpoints' veto sets overlap). Each interior site adds exactly two more bad shifts, disjoint from both endpoint sets and all other interior sets. Forcing both endpoints safe and all ℓ interior sites vetoed has precisely

    Σ_(j=0..ℓ) (−1)^j binom(ℓ,j) ∏_(i=1..r) (p_i−e_i−2j)

choices of the shift mod ∏p_i, by inclusion–exclusion on interior sites that must not survive. Sum this over old starting positions and over blocks of a fixed size to obtain the new gap histogram, with multiplicity counted in one enlarged period.

For ℓ=r, each added prime must veto exactly one interior site. The count per block is r! 2^r, regardless of the endpoint overlap or the new primes' sizes. Because gaps are strictly positive, the overall maximum D_(r+1) only arises from blocks with ℓ=r. Its total multiplicity is therefore exactly r! 2^r times the number of old cyclic blocks attaining D_(r+1).

At Q=105 the old scan gives D_1=15,D_2=24,D_3=27,D_4=39. Any two new primes above 49 give cap 27 and exactly 32 maximum gaps per enlarged period (four old maximizing blocks). Any three above 55 give cap 39 and 96 maximum gaps (two old maximizing blocks). This is an adaptive codebook theorem on addresses, not a statement about actual consecutive primes.
