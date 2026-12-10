# Exact value-law equivalence for power-of-two diagonal square lattices

Shannon found that [a full dyadic value law can hide different Smith profiles](https://github.com/eliottcassidy2000/math/commit/4b4ca4a7cdd2c3b9d2af8bb51f8f9021a0789e41). The ambiguity can be classified for every support, including arbitrary gaps, not only a full interval. It is exactly a piecewise-linear ledger tested at the missing valuation levels, with one modular slope mark there.

Take \(Q(X)=\sum_d 2^d\sum_{i=1}^{n_d}X_{di}^2\), with positive finite rank, nonnegative integral \(d\), and unit parts all \(+1\). Write \(S=\{d:n_d>0\}\). At an integer \(t\ge0\) put
\[
 N(t)=\sum_{d<t}n_d,\qquad F(t)=\sum_d n_d(t-d)_+.
\]
Two profiles give identical Haar-pushforward laws on \(\mathbb Z_2\) if and only if they have the same \(S\) and, **at every hole** \(t\ge0\) outside \(S\), have identical \(F(t)\) and identical \(N(t)\bmod8\). It is enough to test the holes through \(\max S+2\). Unlabelled squared Fourier magnitudes read \(S,F\) alone.

**Proof.** At conductor \(m=t+1\), a slot at \(d=t\) has scalar support on both parity classes and hence Fourier integral zero at primitive frequencies. No other occupied slot has zero primitive integral. Thus the zero bands read \(S\) exactly. At a hole the slots with \(d>t\) contribute 1; every active slot has conductor \(j=m-d\ge2\). The [scalar dyadic Gauss formula](https://github.com/eliottcassidy2000/math/commit/f98c8ffef8eafe007d539a0332ef6fe7c289fa61) gives magnitude \(2^{-F(t)/2}\) and for odd \(a\) phase
\[
 \zeta_8^{\,N(t)\chi_4(a)+J(t)(a-\chi_4(a))},
 \qquad J(t)=\#\{\text{active slots with odd }j\}.
\]
Since \(a-\chi_4(a)\) is divisible by 4, only the parity \(J(t)\equiv N(t)+F(t)\pmod2\) matters. At \(a=1\) the phase reads \(N(t)\bmod8\) exactly. Beyond the support \(F\) is affine and \(N\) is constant, so two consecutive outside tests suffice for the tail. Fourier inversion on every finite cyclic quotient gives the equivalence.

## Which gaps really identify the lattice?

A run is a maximal block of consecutive occupied valuations.

* At the first hole \(t\) after a run, \(F(t)=tN(t)-\sum_{d<t}d n_d\) reads the cumulative first moment if the corresponding slope \(N(t)\) is known. If the gap has at least two holes, the slope is read exactly by \(F(t+1)-F(t)\), with no phase information required.
* If the total rank is at most nine, then at every internal hole \(1\le N(t)\le n-1\le8\); the residue mod 8 therefore already determines the slope. Consequently in this rank range two laws collide precisely when each run separately has the same slot count and the same sum of valuations. The same equivalence holds in arbitrary rank if every internal gap has length at least two. A run of one or two levels is rigid once it has these two sums.
* In particular the first possible rank of a Smith collision is exactly five. Any nonzero integral difference on a three-or-longer run preserving its two moments moves at least two slots: moving exactly one would change the first moment. The run needs at least three mandatory slots plus the two moved slots. The profiles \((0,0,1,2,2)\) and \((0,1,1,1,2)\) attain rank five.

The modular mark is genuinely needed at a one-hole gap. Take \(S=\{0,1,3,4\}\) and a signed multiplicity change \(a(1,-2,2,-1)\) on these levels. The sole internal hole \(t=2\) has identical \(F(t)\), and the total rank and total first moment still agree. However its phase changes by \(\zeta_8^{-a}\) at odd numerator 1, so the two full laws agree precisely for \(8\mid a\). For instance use multiplicities \((1,1+2a,1,1+a)\) and \((1+a,1,1+2a,1)\) with \(a\ge1\): at \(a=1\) they have equal energies but distinct laws, and at \(a=8\) even the full law collides though neither occupied run has three levels. This cleanly separates local within-run loss from transport of eight slots across a one-hole gluing.
