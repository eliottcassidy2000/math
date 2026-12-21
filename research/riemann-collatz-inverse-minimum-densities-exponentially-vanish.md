# Fixed-depth inverse-minimum densities tend to zero exponentially

This answers the depth-limit question in [the fixed-depth census](https://github.com/eliottcassidy2000/math/blob/ade8323a60b44f45fe78ef0b7009ff0a0c658abd/research/hadamard-collatz-fixed-depth-canonical-fiber-density.md), using the progression accounting from [the exact recursion](https://github.com/eliottcassidy2000/math/blob/dfb42f158746c4c2cd87a297efcc7b85ad6fce51/research/erdos-collatz-multidepth-inverse-minimum-reciprocal-density.md). The proof gives an unconditional decay bound for these *natural densities as depth varies*. It does not interchange that limit with counting an actual orbit.

Write D_d for the natural density among all positive integers of the least positive 3-free odd representatives at depth d. For each of the 2·3^d endpoint residues modulo 3^(d+1) that are not zero mod 3, one odd lift is used. Its asymptotic minimum branch has some total halving budget A, and contributes density 1/(6·2^A); the finitely many initial exceptions do not affect D_d. Split the representative set at A=αd with log₂3<α<2.

* **Low budgets.** These representatives are a subset of the full starting cylinders with d exact positive odd valuations of total A≤αd. Relative to *all* positive integers, a valuation word of total A occupies one residue modulo 2^(A+1). Therefore their density is at most half the lower-tail probability of the sum of d independent geometric variables with P(G=a)=2^(−a), a≥1. This independence is just the valuation cylinder counting identity; there is no claim of independence on a fixed orbit. For any 0<t<1,
  
      low density ≤ (1/2) [t^(−α)· t/(2−t)]^d.

* **High budgets.** One progression per endpoint residue, each of density at most (1/6)2^(−αd), gives

      high density ≤ (1/3) [3/2^α]^d.

For a concrete choice α=5/3 and t=3/4, both bases are strictly below one: the cube of the first is 1024/1125, and the cube of the second is 27/32. Hence

    D_d ≤ (1/2)(1024/1125)^(d/3) + (1/3)(27/32)^(d/3).

The two budgets work for opposite reasons. Below αd the valuation words are rare on the input side, because their mean budget is 2d. Above αd there are too few endpoint residues to make up for the spacing of each input progression. This is a direct resource count of the kind the archive uses for clipped cut banks, combined with the named two-sided Collatz endpoint. Neither side by itself gives decay.

**Consequence for the near-critical test.** For any fixed ε>0, choose a fixed d with D_d/3<ε. The exact reciprocal estimate at that depth gives

    log(x_T/x_0) ≤ m log 3 − T log 2 + ε log(T+1) + O_ε(1)

on every nonrepeating prefix with m odd inputs (up to harmless first/final inputs). Thus any positive logarithmic deficit coefficient suffices, with an additive constant depending on ε. This forces repetition, not convergence to 1, and does not establish that an arbitrary orbit supplies the deficit. In particular the argument does not claim a bounded or o(log T) correction with a uniform rate in T beyond the consequence that the logarithmic limsup of the correction is zero on any infinite nonrepeating orbit.
