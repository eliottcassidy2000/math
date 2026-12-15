# Exact local square density from the shared root tree

Extend the [mixed signed rail's 11-adic triangle](https://github.com/eliottcassidy2000/math/blob/7abce1be1ca80467f505edc7b271113bf4dd0610/research/fermat-mixed-signed-rail-odd-root-triangle_20261215.md). Fix an odd prime p, and a finite bank of quadratics over Z_p with unit leading coefficient and unit discriminant. These include the full offset tests after the named affine steps at good odd primes with invertible multipliers. The following is an exact simultaneous test and density formula; it does not assert that arbitrary prescribed rails follow an actual offset.

Let R be the set of **distinct** Z_p roots in all the split quadratics, retaining the list of tests using each root. Put Δ=max v_p(a−b) over distinct roots in R, with Δ=0 if there is no such pair. Nonsplit quadratics have no root mod p and contribute only their unit Legendre check on initial residue classes. Use root digits through depth **D=1+Δ**, not a terminal Boolean record per polynomial.

## Terminal cells and their exact mass

Organize residues as a tree of p children, and stop whenever a cell no longer contains a root, or contains just one distinct root and has depth ≥1. Begin at depth one so the nonsplit unit checks are fixed.

- In a cell with no root, every split-root distance has fixed valuation and fixed first nonzero digit; therefore each square check is constant. If all pass, the entire cell contributes its Haar mass p^(−depth); otherwise none.
- If a cell at depth d contains only r, the tests not using r are already constant. If any fails, discard this cell. For a test using r, write F_j(h)=(h−r)G_j(h). Its other root is distinct mod p by unit discriminant, so G_j(h) is a unit of constant quadratic character on the cell. At h=r all these tests vanish. Away from r, they require v_p(h−r) even and a unit character for h−r matching that of G_j(r). If these requested characters disagree, exactly the single point r survives, contributing zero mass. If they agree, the contribution of the whole leaf is
```
 [p/(2(p+1))] p^(−e),  e the least even integer ≥d.
```
For each even valuation k≥d, exactly half of the unit directions pass. The shell mass is (1−1/p)p^(−k)/2, giving the stated geometric sum. If the task demands nonzero square values, remove the root point; the density is unchanged.

These two cases exhaust the tree at depth D, by definition of Δ. To evaluate a root-free cell that splits off at depth d, each distance needs just at most d base-p digits. A one-root leaf needs only the derivative characters and the already fixed outside checks. Thus the bank admits a p-adic solution iff some root-free leaf passes or some one-root leaf survives the outside checks; admissible isolated points and positive-mass sets are recorded separately. The number of visited child cells is at most p(1+|R|D) because the only expanded cells are ancestors of roots. If the bank is given by rational polynomials integral at p, Δ is bounded by half the valuation of the discriminant of their squarefree total product (normalize to monic). This follows from its product of squared root differences; integrality gives nonnegative valuations, including in an algebraic closure. Test incidences of exact common roots by taking polynomial gcds, not by assuming equality from finite digits.

## The triangle and a warning about density zero

In the actual p=11 example, the residue r=3 is the only survivor of the first square tests. It still contains two distinct roots, whose next digits require 102 and 36 mod 121. Splitting the cell once more leaves no passing subcell. This is a genuine root-separation cost, not a global sign incompatibility inferred from pair checks. Conversely, if the roots had been identically equal and the derivative characters opposed, the root would give a p-adic solution of density zero. Calling that cell empty would incorrectly reject a genuine p-adic solution; calling it a positive-mass sector would also be wrong.

The result combines the signed CRT common-support test and the valuation register: one has to retain exact shared roots and the phase of the first differing digit, not merely how many individual conditions can lift. It yields no absolute shtuka or Fermat-prime exclusion.
