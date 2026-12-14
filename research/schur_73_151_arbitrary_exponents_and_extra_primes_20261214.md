# Sharp short-hop counts throughout the rectangular 73–151 power family

The [bottom absorption](https://github.com/eliottcassidy2000/math/commit/01053beb76ce7186a596d1d1085b021686bb488d) and [equal-exponent diagonal lift](https://github.com/eliottcassidy2000/abstract-structures/commit/d47cf99bccd808acb658541240409427adbe16f9) extend to arbitrary exponents a,b≥0, not only a=b. At terminal gcd g=73^a151^b, put O=8a+10b+240ab. For either hop cap three or four the exact optimum is
    (m+1−O)/2 + floor(O/3).
One may append any odd coprime factors whose primes either have even doubling order or have a perfect unit-orbit packing; recompute O as the sum of φ(d)/ord_d(2) over odd-order divisor strata d>1.

## Match diagonals, then use height to pay the rectangular excess

The local orders at powers are 9·73^(i−1) and 15·151^(j−1), respectively, since 2^9−1 and 2^15−1 have exactly one factor of the corresponding prime. They keep gcd three between clocks. Thus reduction to residues mod 73, 151, or 73·151 respectively is bijective on the marked orbit sets of each pure or mixed additive-order stratum. For the first min(a,b) paired levels use the complete 73·151 absorption at equal heights, and fill other mixed strata with their unit-only cube-root packets. In CRT coordinates the identity of a mixed Schur triple lifts by choosing its first two terms and summing; if its output is pure, choose that pure term first and solve for a mixed input. This preserves the prescribed additive orders. Two mixed terms plus a pure term cause no change in the lifting argument if the pure term occupies either input slot.

Only the excess pure levels on one prime remain. On three such levels (in increasing additive order), pair opposite orbits on the two upper levels. Each upper opposite pair absorbs an arbitrarily chosen orbit of the lower level: embed a representative W of that lower additive order into the larger ring, take a unit A of the chosen upper class, and put B=W−A. Since W is divisible by the prime, B is in the opposite class to A, using bijectivity of reduction on orbit sets. The two upper levels each offer I/2 pairs for I lower orbits. All three levels are therefore covered.

The excess now leaves at most two levels to patch.
* At 151 one level has three Schur triples, and two levels use six, optimal in either case given their 10 or 20 orbits.
* At 73 one level has two triples. For two levels, on the upper level use the triples 1+5=6 and 72+68=67 (mod 73), leaving the opposite pair represented by 11 and 13. On the lower level use two triples, then absorb any one of its leftovers into that upper pair. This gives five disjoint triples on sixteen orbits, optimal. The ordinary 73 and 151 witnesses are listed in the bottom absorption replay.

Every component of the packing except the final one- or two-level patch uses a number of orbits divisible by three, so this attains floor(O/3) globally. For the appended prime factors, a divisor stratum involving any even-order prime has even order and makes no contribution. Any new odd-order stratum contains a good prime and tiles using the [mixed quotient-fiber lift](https://github.com/eliottcassidy2000/math/commit/1ab02759b9397772385581746e1c7b3b43b4c429); this contributes an exact multiple of three new triples' worth of orbits and leaves the patch unchanged. The [cubic-character criterion](https://github.com/eliottcassidy2000/math/commit/7495657d60df768162344eba9afed57157344ebf) supplies further good primes whenever the unit doubling-quotient size is divisible by three.

The reusable distinction is quantitative: a mixed packet transfers one layer of pure defects sideways; an opposite pair transfers one defect downward in height. Neither operation alone gives the rectangular classification.
