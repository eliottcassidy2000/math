# Sharp all-prime deletion loss when every original mask passes

Fix \(m\). In a bank of \(R\) names whose options have at most \(m\) sites per *union of options*, suppose every mask is admissible at every prime. There is a subbank whose full union is admissible at every prime after deleting at most
\[
 O_m\!\left(\frac{R\log\log R}{(\log R)^2}\right)
\]
names. For each \(m\ge2\) this is sharp in order: [Euler's two-singleton CRT example](https://github.com/eliottcassidy2000/math/commit/97485dbf967d8b4618ceccc20d8db21afc43dc9f) already gives the matching lower bound at \(m=2\). The sharpness concerns unrestricted site locations, not short-span Gilbreath guards. If \(m=1\) there is no loss because the original union is already admissible.

**Key upgrade: a Hall-deficient shore costs at most \(m-1\) names at one prime.** For a given prime, link each residue to each guard whose union hits it. A matching saturating the residue shore would choose one witness name per residue; selecting appropriate local options then gives a mask covering the prime, which is forbidden. Hence Hall gives a nonempty residue set \(S\) with \(|N(S)|<|S|\). Each guard in \(N(S)\) touches at most \(m\) residues in \(S\); the sum of the degrees over \(S\) is at most \(m|N(S)|<m|S|\). Some residue therefore has degree at most \(m-1\). Delete its neighbors. This sharpens the [earlier \(p-1\)-per-prime deletion](https://github.com/eliottcassidy2000/math/commit/0db128bfc7d33553484cef780b41d6e02d6bba5b) by counting the deficient shore's incidences before choosing the residue.

Let \(z=32m R\log\log R/\log R\). Applying the lemma at every \(p\le z\), and taking the union of all required deletions, costs at most \((m-1)\pi(z)=O_m(R\log\log R/(\log R)^2)\) by Chebyshev.

Now apply the [sparse named deletion step](https://github.com/eliottcassidy2000/math/commit/0a4899312d187f629bdb3f55d4ffad8feff097a8), with probability \(b=(\log R)^{-2}\) instead of \(1/\log R\). To detail the changed parameters, consider \(z<p\le mR\). At least \(p/2\) residues have degree \(\le D=\lceil 2mR/p\rceil\), and if none of these is already a hole, greedily take at least \(p/(2mD)\) disjoint nonempty name neighborhoods. One chosen neighborhood intersects at most \(mD\) others including itself. Their deletion tests are independent; each succeeds with probability at least \(b^D\). Since \(D\le1+\log R/(16\log\log R)\), this is at least \(R^{-1/4}\) for all large \(R\). The exponent in the failure bound \(\exp(-p b^D/(2mD))\) is at least \(c_mR^{3/4}/(\log R)^2\). Summing over at most \(mR\) primes gives \(o(1)\). All \(p>mR\) are automatic, and by Markov an outcome with no failures and at most \(2R/(\log R)^2\) random deletions exists. This finishes the upper bound.

The proof does not assume disjoint physical sites or any span bound. Unlike the near-entropy theorem for a subset of passing masks, it uses that **no** mask can cover a single wheel; when even one mask can do so, the matching obstruction at that wheel may disappear. It does not prove prime adjacency.

## Three archive transfers

- [The matched crown cut](https://github.com/eliottcassidy2000/math/commit/9458aa4bab40418d098a4f7c77747568b119f0f5) uses matching before counting a proper shore's boundary. The deficient shore here reveals an inexpensive target residue.
- [Erdős 600 mandatory coverage](https://github.com/eliottcassidy2000/math/commit/a002004e161acf040918b01521e92b00f5f93efb) separates total multiplicity from first uses. Here a name witnesses only one residue in the matching, but may touch \(m\) in the incidence count.
- [The Sudoku no-reread stack](https://github.com/eliottcassidy2000/math/commit/2fed35df560b77b572bc8b4c0a8b9b4f33392991) keeps physical access separate from output labels. The large-prime random tests are independent only after their physical name neighborhoods have been separated.
