# The split-field lag census is counted by a second elliptic curve

**Scope:** finite-field point counts for the public [elliptic tournament lag](https://github.com/eliottcassidy2000/math/blob/0fa2e7d84a26491a3d8b926d532ff658737e7a53/research/fermat-elliptic-tournament-lag-correlation.md). This is the (q≡1\bmod4) complement to [Erdős’s nonsplit-field census](https://github.com/eliottcassidy2000/math/blob/fc63c9d26b381dc45e9252de7a2f707b6c1e7ed2/research/erdos-elliptic-tournament-lag-mod-sixteen-trace-census.md); it is not a BSD rank statement.

Let q≡1 mod 4, s=1/h, h≠0,±1, and use the smooth curve E_s: y²=z(z+1)(z+s²). Set X=χ(s), Y=χ(1−s²). Write N_s for its rational point count. Its residue is exactly

`N_s ≡ 8 mod 16 if X=Y=−1, and N_s ≡ 0 mod 16 otherwise.`

In particular the centered lag covariance never vanishes when q≡1 mod 4: zero would require N_s=q+1, but 8 always divides N_s and cannot divide q+1. Together with the nonsplit-field test, a zero in any odd field is possible only at q≡7 mod 8; the known symmetry-forced examples in that class do not classify all zeros.

## A two-sign test invariant under all the dihedral moves

All three two-torsion points are rational. The root at zero always halves, with half coordinates z=±s; the cubic values there are s²(1±s)². Since −1 is a square, the root at −1 halves if and only if Y=+1 by the [split-cubic halving criterion](https://people.math.ethz.ch/~halorenz/publications/pdf/div2.pdf#page=4), which asks for square differences from all the other roots. If it halves, two independent root points halve, so the rational group has at least 16 points in its 2-primary part. If Y=−1, the root at −s² does not halve either, since adding it to the already divisible root would give the root at −1. The rational 2-primary part has cyclic factors of orders 2 and 2^k with k≥2. It reaches order 16 exactly when at least one of the two z=±s halves again. For z=s the three square tests are s, 1+s and s(1+s); for z=−s they reduce to −s and 1−s. Signs of s and −s agree, and Y=−1 makes exactly one of 1±s a square. Thus further halving in this case is equivalent to X=+1.

Under the [lag dihedral](https://github.com/eliottcassidy2000/math/blob/733a8572db7a538089d5da1e05b701627822bb33/research/gauss-elliptic-tournament-lag-dihedral-isogeny.md), negation and inversion preserve both signs. The marked move sends s to (1−s)/(1+s) and swaps X and Y: the two new character inputs are (1−s)/(1+s) and 4s/(1+s)². Hence the residue test already descends to [Euler's unmarked scalar quotient](https://github.com/eliottcassidy2000/math/blob/7d637970c82050b0f0844defb836b2200d5ac61c/research/euler-elliptic-tournament-lag-j-pair.md), even though either individual sign can disappear.

## The joint histogram

Let a_* be the trace of y²=x³−x over the same field. Over s∉{0,±1}, ΣX=ΣY=−2 and ΣXY=−a_*. For the first identity remove ±1 from the zero sum of χ(s). For the second, the full sum χ(1−s²) is −1 by difference-of-squares counting, and s=0 contributes 1. For the third, multiply the characters, and note that changing x³−x to its negative does not change its character since −1 is square. Expanding (1+εX)(1+ηY)/4 gives joint counts:

- (++): (q−7−a_*)/4;
- (+−) and (−+): each (q−3+a_*)/4;
- (−−): (q+1−a_*)/4.

The last count is exactly one quarter of the point count of y²=x³−x. Thus an entire sixteenth-residue histogram of one tournament's lag family sees a second elliptic trace. For q=29 there are 10 lags with N_s≡8 and 16 with N_s≡0; the auxiliary curve has 40 points. A direct character-sum replay checked 6,822 smooth lags over the 37 primes q≡1 mod 4 from 5 through 397, including the joint-class condition for the first residue and the auxiliary point-count identity. The proof works over any finite field of this congruence class, not just those tested.
