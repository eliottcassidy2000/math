# A full torus-cover clock cannot be thinned on its own support

The [torus-cover construction](https://github.com/eliottcassidy2000/absolute-shtuka/blob/cd922d13e76adcab582ceea166aa6e154f60e5e8/sources/artin-unrestricted-long-clock-exact-limit.md) amplifies the winning finite nonlattice clock to long named harmonic progressions. Can one keep its addresses but erase most sheet copies and reweight? **Not if the base addresses have full named-moment rank.** The result already holds at an order slightly below the order obtained from the full cover.

Use unit turns. Put H_j={a∈Z^d: max(0,a_1,...,a_d)−min(0,a_1,...,a_d)≤j}. Let x_1,...,x_n be allowed base addresses on the d-torus. Assume their character evaluation matrix on H_j has column rank n. Suppose base weights w_i>0 are exact for H_j. On the m-cover use only the inherited sites (x_i+l)/m with l∈{0,...,m−1}^d. **For k≥mj+m−ceil(m/(d+1)), every positive exact law for H_k on this support must give weight w_i/m^d to each inherited site.** In particular the lifted [ten-state three-tone clock](https://github.com/eliottcassidy2000/math/blob/0d0a8728ef915b8a927806a85701c60dca7ecda3/research/riemann-artin-three-tone-endpoint-unique-weights.md) requires all **10m²** of these sites, already for k≥2m+floor(2m/3). This is not a lower bound on new addresses or arbitrary clocks.

## A full base test in every residue

Given r∈(Z/m)^d, mark 0 and its d entries on the m-cycle. Some cyclic gap has length ≥ceil(m/(d+1)), including when entries coincide. Cut there: choose integer lifts of the marks in an interval of width at most m−ceil(m/(d+1)) and then translate all marks by the lift of 0. This represents r by an integer vector b with 0 among the marks and hex span at most that width. The span is subadditive, so b+mH_j is inside H_k. If r≠0, none of those addresses is the zero character.

Write p_(i,l) for an unknown mass on sheet l above x_i, and U_i(r)=sum_l p_(i,l) exp(2πi r·l/m). At character b+ma the measured moment is

    sum_i exp(2πi b·x_i/m) U_i(r) exp(2πi a·x_i),   a∈H_j.

For r≠0 the measurements vanish; full column rank and the nonzero diagonal phase yield U_i(r)=0 for every i. At r=0 the total base masses U_i(0) solve the exact moment equations for H_j and hence are w_i by the same rank. Inverse finite Fourier transform on the sheet group gives the result. Necessarily the base sites are distinct on the phase torus, since otherwise two columns coincide. For the ten-state clock the cited real ten-row invertible matrix lies in the complex row span of H_2, so it certifies the required rank.

## Cost of a single missing address with bounded leakage

The same reasoning is stable on the inherited support. Fix a left inverse for the *base* evaluation matrix, with maximum absolute row sum B. If each nonzero H_k report has modulus ≤η and the total mass is 1, each component error on every residue block is bounded by Bη, independently of m. The diagonal phases have modulus one. Fourier inversion gives the uniform coordinate bound

    |p_(i,l)−w_i/m^d| ≤ Bη.

Therefore deleting any inherited state forces η≥min_i w_i/(B m^d). Conversely, deleting a smallest-weight state of the uniform lifted law and renormalizing causes all off-diagonal moduli to equal its removed weight divided by the surviving total mass, exactly (min_i w_i)/(m^d−min_i w_i), for k in the original exact range up to m(j+1)−1. Thus the first missing state's leakage cost is of order **m^(−d)** for fixed base clock. Nothing here excludes moving the physical addresses; the obstruction is to hiding a missing sheet while keeping the same labeled phase bank.

The covering argument is a finite analogue of local descent: it separates the base moment rank from the extra residue labels. It applies to timing clocks, not to arithmetic descent across primes or Artin zero location.
