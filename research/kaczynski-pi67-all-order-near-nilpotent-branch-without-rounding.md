# All-order near-nilpotent dichotomy with an exact unwrapped branch

2026-12-22. Extends Euler's [approximate quartic clock](https://github.com/eliottcassidy2000/math/commit/c4245bbdf1c457901f7d70e3a2fb52f9264c3490) beyond rational inputs or exact modular zero, using the [common-lift effective horizon](https://github.com/eliottcassidy2000/math/commit/6b22f5004006c5891754bf153e15e506a95c10ac). The thresholds are effective but not optimized at large order.

Fix r=d+1>=2. Let S be the finite degree-d common-anchor phase set, on denominator grid N_d, and choose epsilon<1/(12N_d) and 12epsilon<1. There exist finite integers L,R with R>=r, and positive rational tolerance delta, such that any polynomial phase samples x0+f(i), 0<=i<=R, lying within circular distance delta of the closed L-digit clean cylinder union have coefficient vector within epsilon of S. This is the same nested compactness proof as the exact horizon, with tolerance tending to zero (increase R,L and test shrinking rational neighborhoods). It is algorithmically checkable by finite rational polytopes.

Set B=10^D≥10 and let y be any real number with the first (R+1)D+L digits clean. Write theta=centered residue of (B−1)^r y. Put
```
A_(R,r)(B)=sum_(s=r)^R binom(R,s)(B−1)^(s−r).
T_(R,r)(B)=min(delta,epsilon)/(B A_(R,r)(B)).
```
Then either |theta|>=T_(R,r)(B), or, with z=centered residue of (B−1)y, the following is an EXACT identity of real representatives:
```
theta = (B−1)^(r−1) z.
```
In the latter branch every intermediate centered residue of (B−1)^s y is exactly (B−1)^(s−1)z for s=1..r, not just close to it.

## Proof

For phases j=0,...,D form c_(j,s)=(B−1)^s 10^j y mod 1, s=1,...,d. The true tail at B-clock index i has the exact binomial expansion modulo one
```
{10^j B^i y} = 10^j y + sum_(s=1)^d binom(i,s)c_(j,s)
            + 10^j theta sum_(s=r)^i binom(i,s)(B−1)^(s−r)  mod 1.
```
Indeed the terms of order >=r arise by multiplying the same real representative theta by integer powers of B−1. If |theta|<T, the error from discarding those terms is <delta for every sampled i<=R and j<=D. Thus the degree-d polynomial associated to each phase lies in the finite common-anchor neighborhood; select labels a_j∈S within epsilon of c_j.

The true phase transitions are c_(j+1)=10c_j modulo one. At the final seam
```
c_D=J c_0 + theta e_d mod 1.
```
Here J is the binomial translation c_i→c_i+c_(i+1) with last coordinate unchanged, and e_d is the last coordinate vector. Label errors are bounded by 11epsilon on ordinary steps and 3epsilon+|theta|<=4epsilon on the seam. Since label differences are on the N_d-grid these inequalities force a_(j+1)=10a_j and a_D=Ja_0 as exact modular relations. Hence J a_0=B a_0; by the [all-order common-lift seam rejection](https://github.com/eliottcassidy2000/math/commit/246b8b85cc8f4b999e71c68ba7291955622baa42), a_0 and every a_j are zero.

Lift each actual c_j into centered representatives of magnitude <epsilon. Now ordinary steps and the seam are exactly the same equalities over the reals: the integer discrepancy would have magnitude <11epsilon or <4epsilon, respectively. Therefore
```
(B I−J)c_0 = theta e_d.
```
Solving the upper-triangular chain gives (B−1)c_(0,d)=theta and (B−1)c_(0,s)=c_(0,s+1) for each s<d. This is the displayed exact branch identity. No rationality or rounding assumption about y is used.

## Consequences and limits

If theta=0 the result recovers the exact rational clock exclusion unless the first-order residue is itself zero. If theta is very small but |z| exceeds T/(B−1)^(r−1), the exact branch is impossible, and the finite clean tape is rejected. The threshold can be made a simple power in B: A_(R,r)(B)<=2^R B^(R−r), hence it suffices that |theta|<min(delta,epsilon)/(2^R B^(R−r+1)). In particular it is an explicit condition on the precision and the actual marked lift, not on a nominal vanishing order. For order four the specialized five-sample argument is far more efficient, requiring only a constant/B threshold. No such uniform sharp constants are claimed for general r.

The next major mathematical step is still to produce arbitrarily late pi tails for which one of the arithmetic residue tests fails. This theorem supplies a family of exact necessary conditions, not that missing input.

## Archive mechanisms
- [Four-gluing compatibility and all-order scalar clock](https://github.com/eliottcassidy2000/math/blob/main/research/projective-four-gluing-all-order-scalar-clock.md): the common chart matters when comparing multiple successful overlaps. Here the same phase-grid label must transport through both decimal and Pascal comparisons.
- [Fixed-residue lattice gluing rank process](https://github.com/eliottcassidy2000/math/blob/main/research/littlewood-fixed-residue-gluing-rank-process.md): retain every prescribed residue and its later refinement, rather than using independent favorable completions. The near-nilpotent branch preserves the actual triangular residue frame.
- [MRB shared Frobenius guard horizon](https://github.com/eliottcassidy2000/math/blob/main/research/mrb-frobenius-guard-sharp-homogenization-horizon.md): a small error/mixture does not imply an independent homogenized law. The present threshold is a sufficient no-wrap condition and the small-error branch is an exact identity, not homogenized approximation.
