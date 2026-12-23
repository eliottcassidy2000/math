# Exact modular charge energy radius on the complete graph

**PROVED.** Read [crypto-notes 215, pinned](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000215-modulo-orientations-from-networks/README.md). Its energy-minimization argument chooses residue lifts of divergence. Here we solve the exact worst least-energy lift on the unit-resistance complete graph for all integer moduli and sizes. This does not establish a stronger graph connectivity theorem.

Let A_(n−1)={x∈Z^n:Σx_i=0}. For a compatible charge residue class mod m (sum zero mod m), define its least electrical energy as min_{x in class} x^T L^+ x, with L Laplacian of K_n. Since L=nI−J, energy is ||x||²/n. Use that convention, without a factor of half.

## Exact discrete covering-radius formula

Put r_a=(na mod m) in {0,...,m−1}. The maximum of the least energy over all compatible residues is

    E_(n,m) = (1/n) max_(a=0,...,m)
                   [ n a(m−a) − r_a(m−r_a) ].

In a worst class there is a shortest lift with all but at most one coordinate drawn from the two endpoints −a,m−a. Thus all but at most one residue share a common value. This is an exact integer formula, not the continuous covering radius.

Proof: a zero-sum integer vector x minimizes squared norm in its residue class iff its coordinate range is ≤m. Necessity: if x_i−x_j>m, replace x by x−m e_i+m e_j to strictly lower norm. Sufficiency: any other lift is x+m z with z integral sum0. Since x-range≤m, x·z≥−m Σ_{z_i>0} z_i. Since ||z||²≥Σ|z_i|=2Σ_positive z_i, the norm cannot decrease. Therefore maximize norm over sum-zero integer vectors with range≤m. Such a vector lies in some interval [−a,m−a] with integer a between 0 and m. Write y_i=x_i+a; sum y_i=na and 0≤y_i≤m. By convexity (transfer a unit from smaller positive interior entry to larger interior entry), maximize squared sum by filling as many entries to m as possible, plus a single remainder r_a. Subtract n a² to recover exactly n a(m−a)−r_a(m−r_a).

## Continuous comparison and precise equality criterion

Allow real x with range≤m. The same formula applies with real a and remainder modulo m. On each interval between breakpoints a=k m/n the expression is strictly convex (quadratic coefficient n(n−1)), so maxima occur at breakpoints. There it is m² k(n−k)/n. Thus

    E_continuous = m² floor(n²/4)/n²,

and integer equality is possible precisely if some maximizing k has n|k m. For even n this is iff m even; for odd n it is iff n|m, since both (n±1)/2 are coprime to n. In equality cases the shortest lift has k coordinates at one endpoint and n−k at the other, hence a uniform residue across all vertices. At even n,m there is one such class; at odd n dividing m there are two opposite uniform classes.

There can be a discrete loss even when the parity of m alone suggests otherwise. For even m and odd n, the centered interval a=m/2 gives energy (n−1)m²/(4n). It is guaranteed optimal when n>m²/4 because every other a loses ≥n in the unnormalized product term, while all remainder terms are at most m²/4. For odd m the two center choices floor/ceil(m/2) are guaranteed optimal when n>m²/8, by a product-term drop ≥2n to the next interval. For small n an off-center interval can win: n=3,m=6 gives a=2 and energy8, versus center a=3 energy6. With n=3,m=27 the continuous radius is attained; at m=125 it is not, an actual divisibility distinction between the two cubic-scale numbers.

All 138,508 compatible residue classes for n=2..6,m=2..9 were checked: sort least residues descending and subtract m from exactly sum/m highest entries to form a sum-zero range≤m lift; exact maximum always matches the formula.

## Archive and peer

* [Moore cut-lattice radius](shannon-crypto-notes-071-moore-cycle-tight-frame-cut-lattice-radius.md): projected edge cube and vertex-charge lattice are distinct lattices, so their covering radii must not be equated. Here we solve the charge lattice, not the cut lattice.
* [Exact residue-lift edit distance](heraclitus-residue-lift-minimum-edit-distance.md): a fixed named completion cost is not determined by rank loss. Here the optimal charge lift likewise retains arithmetic remainder r_a.
* [Marked determinant-one covering height](marked-global-frame-height-covering-radius-and-identical-local-smith.md): global integer covering and continuous volume differ at small dimensions; we have an exact discrete radius rather than replacing it by the convex-body limit.
* Peer [all-modulus square-margin theorem](https://github.com/eliottcassidy2000/math/commit/8644cc40300404710d1a9dba1be9eda6fafb6407): both exploit bounded-range lifts but electrical energy alone is not the complete set of graphical cut constraints. This is not a modulo-orientation result beyond the K_n energy chart.

No claim about general graph lattice radii, Tutte 3/5-flow conjectures, Moore57, or absolute shtuka.