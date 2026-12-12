# Rational time offsets expose prime-clock relations without changing the block

The [same-board synchronization lattice](https://github.com/eliottcassidy2000/math/blob/b3891c58481fee59defea134474ffd19d7293d88/05-knowledge/results/nemenyi_prime_heat_clock_synchronization_lattice_20261212.md) detects a rational relation by building a block with large enough common phase periods. There is a dual read: **keep any one block, ignore the phases, and vary only the critical times by algebraic factors**. The resulting attainable time codes recover the same relation lattice. In particular it is enough to test one integer time multiplier at each individual clock to detect whether there is any relation at all.

## The rational time code

Fix distinct prime probes p_i, put v_i=1/log p_i, and let L={c∈Z^k:c·v=0} have rank s. Write B for a matrix with a Z-basis of L as its rows; the lattice is saturated, so B maps Z^k onto Z^s. Fix any allowed replacement block and put D=diag(h_i) for its local phase periods. For a positive common time T, a positive integer q, and a vector a of residues mod q, prescribe
```
t_i = T p_i^(2 a_i/q).
```
This is an algebraic time schedule when T is algebraic. Its log shift is τ=(log T)v/2+a/q, so Bτ=Ba/q. The earlier criterion says that a phase vector r mod D is attained precisely when Br+Ba/q lies in BD Z^k.

If phases are unobserved, some r works **if and only if Ba≡0 mod q**. Necessity follows by integrality; for sufficiency use surjectivity of B to find an integral r with Br=−Ba/q, and reduce it mod D. Thus the time code is exactly the orthogonal complement of L mod q; it is independent of the block. There are q^(k−s) attainable offsets out of q^k. Each admitted offset has the same number of phases as the equal-time schedule: admissible phase vectors form a coset of the equal-time phase subgroup.

One can count offsets and phases together. The bijection (r,a)↦qr+a identifies all pairs (phase,offset) with Z^k/(qD)Z^k. The reachability condition becomes B(qr+a)∈(qBD)Z^k. Hence the realized fraction is
```
1 / [Z^s : (qBD)Z^k] = q^(−s) / [Z^s : (BD)Z^k].
```
This is not an assertion that the local return values at different prescribed times are numerically equal or distinguish every phase at all temperatures. It is a count of attainable same-board schedules.

## Recover all relations, or just test whether there are any

For any fixed prime q, the attainable offset code at denominator q^j determines L mod q^j by taking its orthogonal complement over Z/q^j. This works over that ring as well as over a field: saturation splits Z^k into a basis extending the rows of B, so these orthogonality calculations are coordinate annihilators of a free direct summand. The reductions at every q^j determine L itself, since Z^k/L is free and has no nonzero element divisible by every power of q. Even q=2 gives a finitely checkable **rank read** if all the time-offset decisions are available.

A particularly small family detects existence of a relation. At denominator 2, use only a=e_i. This asks for the single altered time t_i=T p_i with all other prescribed times T (all integers if T is an integer). Every one of these k setups is attainable **if and only if** L=0. If L is nonzero the reduction of B has positive row rank mod 2, so at least one column is nonzero and that single-clock multiplier is impossible. Taking T arbitrarily large causes no change in the criterion. This is a logical equivalence, not an algorithm for deciding that a real flow fails to approach a point from a finite prefix.

## Unconditional small configurations

The archived [two-clock Pell and digit analysis](https://github.com/eliottcassidy2000/math/blob/1f5915af62a45bb088971e49bff84a6009b18877/05-knowledge/results/schanuel_two_clocks_and_log_moments_20261208/TWO-CLOCKS.md) already proves a useful six-exponentials restriction for these same reciprocal prime logarithms: any rational two-dimensional subspace contains reciprocals from at most three distinct prime logs. In brief, if 1/z and 1/w are both in the span of 1/x and 1/y, with x,y,z,w logs of distinct primes, put ρ=x/y. Each relation 1/z=A/x+B/y rewrites as ρz=(x−Az)/B (and similarly for w), while ρy=x. The factors (1,ρ) and (y,z,w) are each Q-linearly independent, and all six exponentials would be algebraic, contradicting the [six exponentials theorem](https://webusers.imj-prg.fr/~michel.waldschmidt/articles/pdf/DION2005proceedings.pdf), Theorem 2.1.

Thus among four clocks the offset code at every denominator q has at least q³ schedules (either q³ or q⁴), and among any bank of at least four it has at least q³. Resonant triples cannot share a pair. These are unconditional limits on what a time obstruction can look like, not a proof that any specific triple is independent. The archive and the heat model now have the same relation object, but their observable reads are different: Benford boxes versus prescribed algebraic critical times.
