# The missing mean in the rare-residue clock is an excursion law

This is a fresh-iid fold model, not a prime-gap approximation. Start a distance-two pair at midpoint residue zero. Use the parameters of the [exact signed-residue clock](https://github.com/eliottcassidy2000/math/blob/7bf0ee80a2971676b1518db2ef33c3d5bb4ecab2/research/gilbreath_signed_rare_residue_exact_fold_clock_20261214.md): fixed modulus g, L sites per residue, N=gL=C+1, symmetric generating rare increment law w supported away from zero, and rare probability ε. Let L→∞ with εL→0. The previous result gives E T=N and T/N⇒Exp(g). Here is the second time scale, which carries the difference.

Write A for the event of leaving zero before the pair merges. Let H be the hitting time of zero for the rate-one continuous-time w-walk, started just after one w-jump from zero. Then
```
P(A) = α = ε/[ε+(1−ε)/L] ~ εL;
Law(εT | A) → Law(H), with convergence of every fixed positive integer moment;
P(T>t/ε)/(εL) → P(H>t) for each t>0.
```
In particular (E[T;A]/N→(g−1)/g), and (E[T;A^c]/N→1/g). More generally for every integer k≥2,
```
(ε^(k−1)/L) E[T^k] → E[H^k].
```

## Proof

At residue zero each fold either merges (probability (1−ε)/L), escapes (probability ε), or waits. The decisive trial is geometric, independent of which outcome wins. Each excursion visits only nonzero signed classes until it returns; no fold can merge the physical pair there, and a rare jump returning to zero does not merge it because its driver residue differs from that of the midpoint before the jump. Thus each trial at zero has the same α, and the number of excursions is geometric on {0,1,…}, with probability (1−α)α^j at j. The durations of the excursions are iid independent of that count; each is the discrete w-walk hitting time, with iid geometric(ε) holding times. This follows directly from the prospective residue update on even functions; orientation signs do not affect durations.

Multiplying an excursion duration by ε replaces each geometric holding time by an independent rate-one exponential in the limit. The finite killed w-walk has a uniform geometric bound in jump count (from every state some path of bounded length reaches zero with positive probability), and the scaled holding times have a uniform exponential moment for all sufficiently small ε. Consequently scaled durations have a uniform exponential moment of some positive order, as do the zero waits, whose scaled mean tends to zero. Conditioned on escape there is just one excursion with probability 1−α. The geometric count and uniform exponential moments give the claimed conditional moment convergence. On no escape, the zero wait has tail bounded by a constant times exp(−t/[2εL]) at t/ε, so is negligible even after division by α. Its k-th moment is O(L^k), negligible against L/ε^(k−1) for k≥2. The consecutive-time tail statement follows because H has no atoms. To compute E H=g−1, write (I−W)h=1−g e_0 for the discrete hitting time vector h with h_0=0, by summing its equations. At zero this gives w·h=g−1; the continuous-time holds have mean one. The no-escape first moment follows either by complement or directly from the geometric zero wait.

## The tail is a positive spectral mixture

Delete zero from the rate-one generator W−I and write the resulting killed generator −B. The entrance law is exactly B1, since W is symmetric and its omitted transition rates form the rows' deficits. B is real symmetric positive definite by reachability, so for orthonormal eigenvectors u_i and eigenvalues b_i>0,
```
P(H>t) = (B1)^T exp(−tB)1
       = Σ_i b_i |<1,u_i>|² exp(−b_i t).
```
The weights sum to one and E H=||1||²=g−1. This makes precise which spectrum the one-scale Exp(g) limit erases.

For nearest-neighbor jumps modulo five, the signed nonzero classes have killed matrix B=[[1,−1/2],[−1/2,1/2]]. The two rates are (3±√5)/4; the slower weight is (5+√5)/10. The first two moments are 4 and 40, by the two-state linear systems or the mixture. Thus the tiny excursions carry 4/5 of the discrete mean, and `E[(T/N)^2] ~ 8/(εN)`. Same coarse fast clock, different slow spectrum as w varies.

Atlas input: [the two-rail geometric delay and marked bias](https://github.com/eliottcassidy2000/abstract-structures/blob/b4c0e1d94891a536e32edeafe2e89986cbb56efd/abstract-concepts/gilbreath-uniform-fold-joint-parity-geometric-factor.md) separates a clock from its observation; here the erased datum is the entire excursion time rather than a last tie. Compare [the critical-scale residue-cycle limit](https://github.com/eliottcassidy2000/math/blob/de88b8c71e36d1b83d9e167cd9312eee6bdca0e3/research/ramanujan_gilbreath_critical_residue_cycle_reset_20261214.md): this calculation separates the two scales when Cε tends to zero, rather than holding it positive.
