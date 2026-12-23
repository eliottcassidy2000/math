# Rule210 exact canonical parity-pure seed and scattering wedge

Cycle 37/223, 000022 (cryptographic proof method excluded). Strengthen the [all-finite-seed stationary Rule210 theorem](https://github.com/eliottcassidy2000/math/commit/8f0ae061ef9ccb3449df7ce0af0c0d2f77eb7c6b).

Every finite Rule210 seed normalized at its leftmost one has a UNIQUE finite seed eta supported at nonnegative even spatial coordinates such that its Rule90 evolution equals Rule210 throughout the entire left wedge x<=t, all t>=0. (Sites outside original lightcone are zero.) This is not simply agreement after long time; the boundary d_j=e_j(j) carries every needed piece of information.

Proof: from previous paired-tail proof d_j is periodic from j=0 with dyadic period P, d_0=1. Define
 alpha_r=Σ_(i=0..r) C(r,i)d_i mod2, 0<=r<P,
 eta(2r)=alpha_r, eta(2r+1)=0, and eta=0 off these indices.
Pascal is its own inverse mod2, so d_j=Σ_(r<P) alpha_r C(j,r) for j<P; both sides periodic with period P by Lucas, hence all j. A parity-pure seed under Rule210 agrees globally with Rule90, since adjacent ones never occur. At the boundary x=t=j, contribution of its cell 2r is the Rule90 impulse at displacement j-2r, i.e. C(j,r). Thus both systems have exactly the same d_j boundary, as well as the constant leftmost diagonal. Both evolve by the same Pascal interior recurrence on even cells, and odd cells within x<=t vanish by the Rule210 zero wave (when k=t+x odd, j=(k-1)/2<t, so t>=j+1). Therefore all interior cells coincide by induction. For uniqueness, distinct finite alpha would have a first nonzero coefficient; the triangular binomial matrix at that index separates their d sequence.

If the reduced boundary fraction is B(z)/(1+z)^R as before, the identity Σ_(j>=0) C(j,r)z^j=z^r/(1+z)^(r+1) shows R=1+max{r:alpha_r!=0}; highest pole cannot cancel since its numerator z^r is a unit at z=1. The last canonical seed position is exactly 2(R-1). Consequently the unique possible eventual-zero stationary column is at its midpoint R-1, and it IS zero eventually iff the canonical even seed is reflection-symmetric (the established Rule90 mirror theorem). All other columns have infinite recurring bursts. This equivalence is now transparent geometrically rather than being a separate polynomial Q test.

## Support bound and new finite evidence
Previous permutation carrier gives P<=4^(m-1) if initial support has m pairs, hence a general exponential bound for canonical size. Exact cycle enumeration of the entire 4-state right-tail permutation for m=1,...,9 (349,524 states in total) gives R<=m in every case, with equality attained. The largest period is nextpow2(m) and largest reduced pole order exactly m. This suggests a much sharper NO SUPPORT GROWTH theorem for the canonical map, still conjectural for arbitrary m. The proved canonical map and stationary classification do not require that conjecture.

Additional exact fiber evidence: among normalized seeds beginning with a one, the number of preimages of any given canonical seed with final nonzero even index 2(r-1), 1<=r<=m, appears to equal (4^(m-r+1)+2)/3 (all m<=9 aggregate counts match; individual canonical-word counts not asserted here). For r>=2 there are 2^(r-2) such words, for r=1 one. This is a target for an all-order combinatorial proof, not conflated with the established scattering theorem.

Replay principle: 4-state local update f(p,q) as in preceding proof, q=0 at right boundary. Enumerate cycles of word permutation p_i->f(p_i,p_(i+1)); read e_0 at each time. Repeatedly divide its one-period polynomial by 1+z while evaluation at 1 vanishes; remaining length is R. The denominator exponent is invariant under cyclic shift of the period (multiply by z, unit at 1). Thus one test per orbit certifies all seeds in it.

## Archive joins
- [July Gregory-Newton certificate audit](https://github.com/eliottcassidy2000/math/commit/2fc531771a33021c6974859b665bb6d2a19cfd67): a finite-prefix test's scope matters, here the dyadic periodic boundary justifies exact finite Newton inversion.
- [Marked Cartier-pole Newton interpolation](https://github.com/eliottcassidy2000/math/commit/de080e44e9421fb3d57f0b3e582b6a343c028cac): denominator pole order is a literal invariant of the retained register, now exactly the canonical support radius.
- [June Zeckendorf/Ostrowski canonical minimizer](https://github.com/eliottcassidy2000/math/commit/1f2165fa155628abb202a054c11ec5614d3bba18): unique canonical representative need not imply original seed uniqueness. Here the entire left cone has one unique parity-pure representative but may have many nonlinear originals.
- Peer affine Fano XOR dependency law: scalar counts miss the specific linear subspace, while the exact Newton register reads it. No transfer to Rule30 is assumed.
