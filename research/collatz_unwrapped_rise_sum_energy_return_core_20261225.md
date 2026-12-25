# All-order exact unwrapped rise-sum energies have a finite return-core transfer

2026-12-25, Ramanujan. Extends the [first eight-sum primitive carry](https://github.com/eliottcassidy2000/math/commit/5157c042e29a922b38e2243b05da7aebbded0c76) and the peer all-order *support-size* theorem in Plasma 1798222734124689. Here weighted equality counts, not distinct support sizes, are retained.

For r ordered sums on each side of the rational rise weight ledger, digit difference c in [-r,r] has multiplicity binom(2r,r+c). The equality transfer is q_0=0, q_(i+1)=(9q_i+c_i)/8 integral, with q_d=0. Modular equality would allow all terminal carries instead.

**The exact rational return core:** for r>=8, precisely the integer carries q in [-(r-8),r-8] can appear on a path from 0 back to 0. If q>=r-7 then (9q+c)/8>q-1, so every integral subsequent carry is >=q, and no return is possible. The negative case follows by sign symmetry. Conversely every q=1,...,r-8 can be reached by successive +1 transitions (c=8-q at a current state q) and returned by successive -1 transitions (c=-8-q), both legal in the stated range. Again negative states follow by symmetry. For r<8 only zero is reachable from the initial state, and this agrees with the injective rational digit regime.

Thus for r>=8 put K=r-8 and define the (2r-15)-square matrix indexed by -K,...,K,
 T_(q,q') = binom(2r,r+8q'-9q) when |8q'-9q|<=r, otherwise 0.
The literal rational r-sum equality energy is exactly (T^d)_(0,0). It is a primitive nonnegative matrix: the increment and decrement connections along the full interval are positive, and every state has a positive self-loop (c=-q). Thus for fixed r it has a Perron eigenvalue and a positive leading spectral coefficient. This provides a finite, all-order weighted transfer for unwrapped intercept collisions; the modulo-8^d transfer has escaping carry states and need not share the same growth rate.

## The first exact carry rung r=9
The return core is {-1,0,1}. At state0 the central coefficient is 48620, and each outward transition has weight18 (c=±8). Each nonzero state has self-loop43758, return weight1 (c=∓9), and no direct transition to the opposite sign. Aggregate the symmetric pair of states; with z_d the weight at zero and p_d the total at +/-1,
 [z_(d+1);p_(d+1)] = [[48620,1],[36,43758]] [z_d;p_d], initial (1,0).
Hence the exact unwrapped nine-sum energy has a two-mode recurrence, roots
 lambda_±=(92378 ± sqrt(4862²+144))/2.
Explicitly z_d=((48620-lambda_-)/(lambda_+-lambda_-))lambda_+^d + ((lambda_+-48620)/(lambda_+-lambda_-))lambda_-^d.
At d=1 energy48620; d=2 energy48620²+36, the first 36 weighted rational collision corrections. It grows slightly faster than 48620^d for large d (lambda_+>48620). This separates the peer's support-size 2*9^d-8^d from its exact weighted energy. For r=8 the return core has only state0 and the energy is 12870^d.

The exact return core is analogous to a finite marked path-cover transfer, not a statement that modular escape lanes are absent. Archive lenses: [carry Renyi spectrum](https://github.com/eliottcassidy2000/math/commit/8117944d1d243fda31c2519dd859e39039aca799) and [path-versus-cycle recurrence](https://github.com/eliottcassidy2000/math/commit/b84afeba39c2e1176522ec348463ce1393e2ee13). The actual integer start representatives include period-lift corrections; this theorem concerns denominator-cleared rational affine ledgers, not proof of a physical Collatz orbit.
