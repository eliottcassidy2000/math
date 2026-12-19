# The worst corner slope for a split modulus grows as its square root

Upgrade the [91-residue corner fence](https://github.com/eliottcassidy2000/math/blob/29c8a8fd691c6bb250c4df2f0fdcdfe4d17dd277/research/shannon-pollock-mixed-91-linear-corner-fence.md). Given any M made of primes 1 mod 3 (with arbitrary exponents), for every center residue mod M there is a same-parity pair d,e≥2 with d≠e, giving a norm divisible by M, with
`d+9e ≤ (12+10/√3)√M+22`.
At a≡0 mod M every allowed pair satisfies d+9e≥2√M. Thus the worst leading corner coefficient (twice the minimum of d+9e) is Θ(√M) uniformly over such M. This bounds the slopes, not how large a must be before the affine winner stabilizes. It gives a finite search of O(M) distance pairs per residue, with an absolute implied constant.

## Proof

Let E be the Eisenstein integer lattice in C, with u=√−3. For each p^k||M choose one of the two conjugate Eisenstein primes above p and put all k copies on its side. This gives π∈E of norm M. Put z₀=(a+3au)/2, which belongs to E for integer a. An offset w=(d+eu)/2∈z₀−πE gives z=z₀−w∈πE and therefore Q=4N(z) divisible by M. The offsets (d,√3e) thus form a translate of a rotated Eisenstein lattice scaled by 2√M, with covering radius R=2√(M/3). (For E the hexagonal Voronoi cell has circumradius 1/√3.)

Take the closest offset to the real plane point (4R+4, R+2√3). Then
`3R+4 ≤ d ≤ 5R+4` and `2 ≤ e ≤ 2+2R/√3`.
In particular d>e, and parity holds since w∈E. The bound follows from d+9e≤(5+6√3)R+22. For every sufficiently large a these fixed wall distances give a strictly positive packet with all four shifted indices distinct and at least 2. The affine deficit formula is `28a²−Q=2a(d+9e)−d²−3e²`.

For the matching order obstruction, if a≡0 mod M then M|d²+3e². For same-parity d,e the latter is divisible by 4, and M is odd. Hence d²+3e²≥4M. Since d,e>0, d+9e≥√(d²+3e²). This applies even if the norm is achieved by different prime-ideal signs, so mixing those signs cannot improve the order of growth in all residue classes.

The argument is an inhomogeneous nearest-lattice-point version of the angular repair. It uses an ordinary principal ideal in an explicit rank-two lattice, not a gluing claim or Pollock coverage result.
