# Minimal comparison degrees and weighted isolated channels for #935

This extends the [independent prime-channel calculation](https://github.com/eliottcassidy2000/math/blob/165ebc4c0ea46c53210f99fbe873e4c60ef0b598/research/erdos-higher-full-independent-prime-remainder-channels.md) from squarefree odd thresholds to arbitrary thresholds and unequal site menus. It concerns the leading linear packing bound, not the unrestricted Erdős upper bound.

## Minimal divisors suffice, even for overlapping channels

Fix a retained threshold r≥3 and bounded discard. Use the [residue-level pair inequalities](https://github.com/eliottcassidy2000/math/blob/142915adc449df653d48ea8bb8745eb52c6fe1ae/research/erdos-higher-full-residue-resolved-ramification-packing.md) with mass z_(i,s)=(r+s)log b_(i,s), coefficient c_(s,d)=(d−gcd(d,s))/(r+s), and right side log F_d(X)−O(1) where F_d(X)=log X/(log log X)^(2d−1). The leading LP normalizes the right side to 1. Only degrees in D={odd primes dividing r}∪{4 if 4|r} are needed. For δ|d:
    
    gcd(d,s) ≤ (d/δ) gcd(δ,s);
    c_(s,d) ≥ (d/δ)c_(s,δ).

Thus any degree d|r, d≥3 is dominated by a minimal divisor δ∈D at every channel, simultaneously for every pair. This reduction does not require independent supports. Also F_d≤F_δ for large X, so in the bounded-discard lower bound it is safe to use only comparisons in D.

## Closed weighted answer when channels are isolated

Assume every allowed remainder is seen by at most one member of D (invisible remainders can be dropped). For each degree d and site i let w_i be the inverse of the largest coefficient c_(s,d) among channels visible there. A site with no such channel is missing. For this degree, the exact leading LP cost L_d is
    
    no missing sites: min(W/2, W−max_i w_i), where W=Σ_i w_i;
    one missing site: W over the present sites;
    two or more missing sites: impossible.

For a degree with k marked sites and none missing, minimize Σ_i w_i x_i over x_i≥0 and x_i+x_j≥1 for every pair. Each site's cheapest way to attain x_i is to assign its mass to a strongest visible channel. We can truncate x_i at 1. If min x_i≥1/2 the cost is at least W/2. Otherwise the unique smallest entry u belongs to one site i; every other entry is at least 1−u. The lower bound w_i u+(W−w_i)(1−u) is linear for 0≤u≤1/2, so one endpoint is optimal. The half assignment and the single zero assignment attain both candidate costs. With a missing site its prescribed zero forces every other entry to one. Two missing sites would make both original marked integers bounded-cofactor times d-th powers, an [effective fixed-pair exclusion at large starts](https://github.com/eliottcassidy2000/math/blob/c0af3e04ee7e4e7dde9e59ee5371e83f0e808b36/research/erdos-higher-full-effective-pointwise-remainder-fence.md).

The total optimum is Σ_d L_d because the visible channels are disjoint. The exact inequalities likewise give ∏ A_i ≫ ∏ F_d(X)^L_d, with bounded discard and fixed menus. In a fixed polylogarithmic box apply the same proof at right side log F_d−O(1); outside the box one coefficient exceeds the entire target if the box exponent exceeds Σ L_d.

For any odd prime p|r one isolated channel is s=r/p^v_p(r); it sees p only. When 4|r, the stripped 2-channel s=r/2^v_2(r) sees 4 only, and doubling this s still sees 4 only but at a lower coefficient. These choices also work with repeated prime factors in r. For example at r=48 use three menus {4,42}, {4,3}, {4,3}. The cubic channel costs 3·26/2=39. The quartic channel has weights (45,17,17), and selecting no quartic mass at the expensive site costs 34 instead of 79/2. The exact result of these comparisons is ∏A_i ≫ F_3^39 F_4^34, leading exponent 73. This is an LP optimum, not a construction of integers realizing it.
