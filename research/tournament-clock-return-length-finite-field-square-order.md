# The first trace-return length is an eigenvalue-square order

The [exact Lucas lifting law](https://github.com/eliottcassidy2000/math/blob/2dc92442669ba68cb9d3e9cce855f1bb68e637f8/research/tournament-clock-prime-power-return-exact-lucas-lifting.md) uses r, the first zero index of the trace recurrence modulo an odd prime ℓ. This seed can be found from a group of half the usual possible size, preserving the distinction between marked line and full transfer.

Let t be the trace, Δ=t²−4 mod ℓ, and S_0=0,S_1=1, S_(n+1)=tS_n−S_(n−1).
* If Δ=0, then S_n=n a^(n−1) with a=t/2=±1, so r=ℓ.
* If Δ is a nonzero square, choose a root a of X²−tX+1 in F_ℓ. Then r is the order of a², which divides (ℓ−1)/2.
* If Δ is a nonsquare, a lies in F_(ℓ²) and its conjugate is a^ℓ=a^(−1). The root belongs to the norm-one group of size ℓ+1, so r=ord(a²) divides (ℓ+1)/2.

Indeed away from repeated roots S_n=(a^n−a^(−n))/(a−a^(-1)). Thus the two eigenlines agree only up to the common scalar after n steps; it is the **square** of the eigenvalue whose order is read. The sign or choice of root does not change it. When ℓ does not divide the marked entry M₂₁, this r is the first physical line return too; otherwise the physical first return is already 1, and r becomes relevant only after the entry's base-depth plateau.

Consequently the seed computation for a square or nonsquare Δ can start from the corresponding half-order bound and strip prime factors whose removal keeps a^(2r)=1. No long recurrence scan is necessary. Across all traces of each type the bound is sharp whenever it is nontrivial: take a generator of the corresponding finite cyclic group and form its trace a+a^(-1). In the split group this gives distinct roots if ℓ−1>2; the nonsplit generator has distinct roots and lies outside F_ℓ for every odd ℓ. The example is a finite-field seed for the ladder, not a line-return claim for arbitrary independent lifts with the same trace.
