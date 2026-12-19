# Unbounded positive-basin spectra behind one truth-table shadow

Extend the [two-map marked-descent countermodel](https://github.com/eliottcassidy2000/math/blob/d42dabea43d6d95d1ee9f0114948e9fe10fa9180/research/hardy-tt-rigidity-collatz-transfer-and-marked-descent.md) for the [TT rigidity transfer](https://github.com/bjoernkjoshanssen/tt-auto/blob/main/TT_RIGIDITY.md). For every positive odd b, let F_b(n)=n/2 on evens and (n+b)/2 on odds. The maps all have *the same parity-labelled 2-adic dynamical model*: multiplication by c/b is an explicit conjugacy from F_b to F_c, and leaves the parity label at each step unchanged (the multiplier is a 2-adic unit congruent to one mod 2). It is even an isometry and a computable bijection with computable inverse. Every degree action is identity. Yet the number of basins on the positive integers is unbounded. The conjugacy is not a bijection on positive integers unless b=c.

## Exact positive basin and period counts

For n>b both branches strictly decrease, and [1,b] is invariant. Modulo b both branches apply multiplication by 2^(-1). Since [1,b] has one representative of each residue, the restriction to it is just the permutation doubling backwards. Thus:
- The basin of a trapped cycle C is **exactly** the union of its |C| residue classes modulo b. Every point enters [1,b], and entry preserves the residue orbit.
- Its natural density is |C|/b, and it has that *same relative density* in every finite parity cylinder. Finite parity cylinders are single residue classes mod 2^r, so this last assertion is exact by CRT, not just density of intersection.
- There are gcd(2^j−1,b) trapped periodic points with period dividing j. The number of cycles of exact period j is (1/j) times the Möbius inversion of that count, namely Σ_(d|j) μ(j/d) gcd(2^d−1,b).
- Equivalently the total number of basins is Σ_(d|b) φ(d)/ord_d(2), with order one at d=1: group residues by additive order d, on which multiplication by 2 has orbit size ord_d(2).

If b=2^ℓ−1 for a prime ℓ, there is one fixed point b, while every other trapped point has period exactly ℓ. Hence there are **1+(2^ℓ−2)/ℓ** positive basins, one of density 1/b and the others each of density ℓ/b. In particular by chopping at any finite depth in the prefix tree we see identical branch possibilities for all these systems even as the unmarked positive basin count grows without bound.

The elementary key is the *second residue register*: the parity model sees the modulus 2^r and the basin is named by the permutation of residues mod b. CRT makes these independent. This makes precise why the marked-recovery step in the rigidity proof matters. Nothing here transfers the finite trap to the 3x+1 shortcut, whose odd branch changes the slope, or proves an equivalence with a finite-group automorphism tower.
