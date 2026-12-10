# Erdős #7: a two-prime terminal cap for one repeated modulus

**Status:** PROVED restricted obstruction. The unrestricted
[Erdős #7](https://conjectures.io/problems/erdos7-erdos-7) is OPEN.
Extends the [terminal divisor cap](https://github.com/eliottcassidy2000/math/commit/8780a340629211875f292f6efa3665ff7e16e9c9)
and is independent of the [synchronized power splice](erdos7_spaced_power_branch_erdos_20261210.md).

Suppose there is a finite cover with all moduli coprime to 6, distinct
except for two different classes at a single modulus A. Remove one of
those classes, n≡a modulo A. Fix distinct primes r,s≥5 not dividing A.
For u in {r,s,rs}, a slot is a divisor d|A whose modulus ud is not used
by the remaining cover; let its number be c_u. Opposite the terminal
branch, no rule is removed or changed. On the terminal branch, existing
ud-rules whose labels agree with a modulo d already pay rows,
columns or single cells of the r×s CRT grid.

**Exact two-prime cap test.** Remove those already paid cells from the grid.
If there exist at most c_r additional rows and c_s additional columns whose
removal leaves at most c_rs cells, the original cover cannot exist:
choose unused divisors of A, independently in each slot group, to fill
the selected rows, columns and cells. The three groups of output moduli
are disjoint because r,s do not divide A. Each new rule has n≡a modulo
its slot divisor d and the required coordinate conditions modulo u.
The result is a distinct covering with all moduli coprime to 6,
contradicting [Hough–Nielsen](https://arxiv.org/abs/1703.02133).
Conversely, given these retained rows, columns and cells, any successful
cap using only the specified slot groups must pass this grid test:
each new rule agreeing with a fills exactly one row, column or cell;
a disagreeing rule fills none. Other unchanged moduli can only help and
are not required by the test.

In particular, even **ignoring** all existing marks,
`max(0,r−c_r) · max(0,s−c_s) ≤ c_rs`
is sufficient for the contradiction.

## Semiprime advance

If A is the product of two distinct primes other than 2,3,5,7, it has
four divisors. When no slot among 5d, 7d, 35d (d|A) is occupied, take
four rows modulo 5 and four columns modulo 7. The remaining one-by-three
strip uses three moduli 35d. No synchronization of exponents in the
input is required. The same argument works for any A coprime to 210
with at least four divisors under the same slot hypothesis.

This reaches the four-divisor case that the one-prime cap cannot reach:
every permissible odd 3-free auxiliary modulus has at least five
residues. It also handles one occupied slot at 7d or 35d (the product
test still passes), and one occupied slot at 5d if it agrees with the
removed branch. Therefore with exactly one occupied slot in these groups,
a hypothetical cover must use a 5d-rule whose d-label disagrees with
**both** repeated A-classes.

The restriction to the three slot groups is deliberate. It gives an
exact small-grid test that can use occupied compatible slots rather
than demanding fresh primes. It does not exclude near-covers with
saturated slots or repeated moduli of fewer than four divisors.

## Addendum: lower limits for multiplicity-three auxiliary templates

Could replacing the 5×7 grid with deeper powers lower the four-slot
threshold? Not while using just two auxiliary primes.

More generally, let P be the finite set of odd primes supporting a cover
whose moduli occur at most t times each, with p−1>t for every p in P.
Write E_p for the chart points avoiding all pure p-power rules; its Haar
mass is at least 1−t/(p−1) by a geometric series. On the product
E=∩_p E_p, the only remaining rules are mixed. The total unconditioned
mass of all rules whose prime support is exactly S, |S|≥2, is strictly
less than t∏_{p∈S}(p−1)^{-1}. Conditioning on E costs at most the
reciprocal of ∏_{p∈S}(1−t/(p−1)): outside S the survivor factors
cancel by independence. The union bound under this conditioned measure
therefore gives the necessary strict inequality
`t · Σ_{S⊆P, |S|≥2} ∏_{p∈S} 1/(p−1−t) > 1`.
Strictness follows from finite moduli even at equality in the displayed
geometric-series approximation.

For t=3 and coprime-to-6 moduli on two primes, the largest possible
left side is 3/[(5−4)(7−4)]=1. Hence four is the exact minimum
multiplicity for the two-prime template problem, allowing arbitrary
prime powers. For a three-prime template at t=3, both 5 and 7 are
necessary: the coordinatewise smallest prime set failing this
condition is {5,11,13}, where the left side is 6/7. This does not
decide whether a multiplicity-three template exists on three or more
primes, or rule out using existing marks in the input terminal branch.
