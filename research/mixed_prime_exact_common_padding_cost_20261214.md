# Exact common padding for mixed-prime cycle trades

Given finitely supported nonzero integer site weights w_j divisible by j, assume the sums on every p-multiplication chain vanish for each sheet prime p in S. Start with disjoint cycle counts m_j=(w_j/j)_+ and m'_j=(-w_j/j)_+. The unique componentwise-minimal common padding is

    C_j = max_{p in S} {0, D_{p,j}−m_j, −D_{p,j}−m'_j},
    D_{p,j} = (sum of w_i along the p-chain through j, stopping at j)/j.

The smallest degree for precisely this discrepancy is sum_j (w_j)_+ + sum_j j C_j. Every larger degree is possible by padding with fixed points. Padding is identical on the base inputs but may take different return translations.

**Proof.** The difference of winding counts is forced to be D_{p,j}, since the difference of upstairs degree-j counts is p(m_j−m'_j−D_{p,j})+D_{p,j/p}. The prefix formula follows by telescoping, and is integral because the omitted tail consists entirely of indices divisible by j. It vanishes past support. With c_j shared cycles, the differences of available winding counts are exactly the integers in [−m'_j−c_j,m_j+c_j]. There are no further constraints: choose the winding counts sitewise and choose which cycles wind. Distinct prime reads make these choices independently. The necessary and sufficient bounds on c_j give the formula.

**Example.** In the [second-threshold classification](https://github.com/eliottcassidy2000/math/blob/76905bc87fe2f589f7c1748a8d88873b34c99b00/research/mixed_prime_collision_rigidity_to_double_threshold_20261214.md), use sheet primes 2 and 3. On chains (a,2a,4a) for a=1,3 take opposite patterns (−12,0,12), or opposite patterns (−6,−6,12). Both have raw degree 24. The 3-read needs no padding: its chains consist of paired opposite weights. In the 2-read only the middle positions need padding. The required winding difference there is of magnitude 6/a, and the available appropriate-side counts are respectively zero or 3/a. The former pattern needs six common 2-cycles and two common 6-cycles, reaching degree 48; the latter needs three common 2-cycles and one common 6-cycle, reaching degree 36. No smaller degree realizes either discrepancy.
