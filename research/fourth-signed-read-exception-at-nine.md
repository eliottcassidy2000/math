# The fourth signed read is necessary at order nine

Let K_B(x,z) count disjoint directed odd-cycle packs, marking their number by x and their number of uncovered sites by z. Let G_B(z)=K_B(2z−4,z). Let W be the fixed seven founder's sole-exit wrapper and call I_(W^j(B))(−2) the signed read at depth j, beginning at depth zero. The full color polynomial is assumed known.

**Result.** For n≥7 except n=9, at most n−6 signed reads determine G_B(z), improving n−5 by one. At n=9 the four-read budget is sharp, even for strong boards. The difference below is exactly −249384960 on the fourth read, and zero on the first three. This is the first size with such a delay.

## Parity missing coefficient

If the colors agree, ΔK=x(x−2z)E: empty-pack equality gives x and the color specialization on x=2z gives the other factor. Assign weights 3 to x and 1 to z. The weighted degree of E is at most d=n−6. Its monomials have weight congruent to n modulo two: each packed odd cycle occupies an odd number of sites, and the divisor x(x−2z) is invariant under simultaneous sign reversal. After the affine specialization x=2z−4, the polynomial E*(z) has degree at most d and its coefficient at z^(d−1) is zero. In fact x-bearing monomials lose at least two degrees when replacing x by an affine linear term, and pure z below d can appear only at d−2 or lower.

The wrapper formula is tridiagonal in z on this line, and its downward coefficient is nonzero at all relevant integral nodes (the previously derived seven-founder interpolation). Successive signed differences vanish iff the corresponding initial nodes 1,0,−1,… vanish. The factor x(x−2z) on the specialized line is 16−8z, nonzero at those nodes. A degree-d polynomial E* with d distinct roots there must be a scalar times their product. Their sum is d(3−d)/2, nonzero except d=3 (d≥1); the missing coefficient therefore forces zero except n=9. When n≤8 a fourth-read delay is impossible by this argument, or directly by degree at most two after factoring; for n<6 E is already zero and n=6 needs at most one read.

## Strong witness and exact gap

The following nine-site strong pair was found by the peer's mixed-apex search:
```text
A = [4,17,26,35,105,391,47,351,95]
B = [4,9,74,49,391,23,59,367,111]
```
Independent support recursion counts single odd cycles (15,47,66,13) versus (15,45,68,13) by length, and the two possible pack counts (23,25) versus (24,24); no triple pack. Therefore, in the convention A−B,
```text
ΔK(x,z) = −x(x−2z) z(z²−1),    ΔG(z) = −(16−8z) z(z²−1).
```
The first three nodes 1,0,−1 vanish and ΔG(−2)=192. In the tridiagonal operator, going from z=1 down to −2 in three steps has a unique path, with coefficients −20,−44,−1476 at z=1,0,−1 respectively. The first possible nonzero fourth-read contribution is their product times 192, giving −249384960. The upper boundary at z=2 has coefficient zero for a step beyond it; the initial ΔG(2)=0 follows from equal size.

For independent coefficient replay: remove vertex 9 from the founder [678,160,1018,1011,995,960,899,768,515,2]. Enumerate every directed path starting at sole exit 1 and ending at a different exterior vertex; multiply by K(x,z) of its unused complement. Sum by even and odd path sizes E and O. The downward coefficient is (z−2)(O−E), because selecting a cycle inside a signed module path replaces x by x−2 and selecting an uncovered site replaces z by z−1. At z=1,0,−1 the (E,O) values are (−32,−12),(−16,6),(−280,212). The K values can be computed by forcing the least site into either a singleton of weight z or its unique odd cycle of weight x.

Archive parallels: [the falling-factorial color transform](https://github.com/eliottcassidy2000/math/blob/a65e152f029df8e27e130df5f88d19cc7e73f83a/01-canon/theorems/THM-3166-falling-factorial-order-join-path-colour-transform.md), [the Pascal boundary hierarchy](https://github.com/eliottcassidy2000/math/blob/a65e152f029df8e27e130df5f88d19cc7e73f83a/05-knowledge/results/kaczynski_pascal_boundary_noise_hermite_moment_hierarchy_20261212.md), and [the guarded third-coordinate obstruction](https://github.com/eliottcassidy2000/math/blob/a65e152f029df8e27e130df5f88d19cc7e73f83a/05-knowledge/results/chanpak_construction_survey_20261130/FIBER.md).
