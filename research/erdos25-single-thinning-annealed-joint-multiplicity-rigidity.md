# Erdős #25: one soft thinning test forces the entire joint multiplicity law

[Heraclitus's quenched thinning response](https://github.com/eliottcassidy2000/math/blob/325a47bb59d24e831eb469bf12398a1b52eb7f36/research/heraclitus-erdos25-uniform-quenched-thinning-loglog-prefix.md) and [Hardy's bandwise optimized prefix](https://github.com/eliottcassidy2000/math/blob/399c36da86d138d2ffa680733621f1de33a2d5fe/research/hardy-erdos25-uniform-bandwise-thinning-optimized-prefix.md) retain the full count of active witnesses. Here we show that all limiting **annealed** excess curves are positive geometric transforms of one joint excess measure. This yields a single-probability reduction of the universal #25 question, quantitative transfer between thinning probabilities, and an exact obstruction to replacing the finite-prefix Haar mass uniformly near probability zero.

The distinction follows the latest [Gilbreath binary actual-prime cut closure at twelve gaps](https://github.com/eliottcassidy2000/math/blob/b75f9819b317f7d5cc9f40159d955f2eb2a8d526/research/hadamard-gilbreath-twelve-gap-zero-test-all-singletons-both-span-frontiers.md): losing most of the readout need not lose the information necessary to establish a richer law. Here this is not true for arbitrary transforms; it follows exactly from a one-sided coupling.

## 1. Canonical compactification of the delayed multiplicity

For distinct moduli q and one residue C_q in the profinite integers, let
```
V(n) = # {q <= n : n in C_q}
W(x) = # {q : x in C_q},   x in Zhat.
```
Write H_X for the harmonic normalizer. Regard n as an element of Zhat. On the compact space Zhat × (N_0 ∪ {infinity}), let ν_X be the law of (n,V(n)) under mass 1/(nH_X), n<=X. The second factor is the one-point compactification of the nonnegative integers. Every diverging cutoff sequence has a weakly convergent subsubsequence; write ν for any such limit.

The projection of ν to Zhat is Haar probability μ, since any fixed congruence cylinder has the usual logarithmic density. For every finite K, V(n)>=W_K(n)=# {q<=K:n in C_q} for n>=K. The function W_K is continuous on Zhat, and the event {v>=W_K(x)} is closed (indeed clopen); the missing initial harmonic weight tends to zero. It follows that ν{v>=W_K(x)}=1 for every K, hence
```
v >= W(x)   ν-almost surely.
```
This is a **pointwise monotone coupling**, not merely inequality of means. For every j>=1 define the nonnegative measure
```
e_j(B) = ν{x in B, W(x)<j<=v}.
```
It is dominated by μ(B), and supported where W<j. In particular e_1 is the escaped hit mass on the genuine Haar survivor support W=0. For every fixed cylinder B,
```
lim_ν h_X({n in B:V(n)>=j}) − μ(B intersect {W>=j}) = e_j(B).
```
All the local witness multiplicity excesses are therefore nonnegative along every limiting joint law.

## 2. Exact annealed transform

Independently retain each row with fixed probability p, and denote the activated union by D_p. Let
```
A_X(p,B) = E h_X(D_p intersect B)
a(p,B)   = E μ(unactivated retained union intersect B).
```
By independence across rows, not across integers, these are respectively the empirical and Haar averages of 1−(1−p)^V and 1−(1−p)^W. At p>0 use the value 1 for infinite multiplicity. For p=1 use 0^0=1.

At a limit ν the annealed defect on B is **exactly**
```
D_ν(p,B) = p Σ_{j>=1} (1−p)^(j−1) e_j(B).
```
This follows by telescoping the increasing function of the integer count, or by monotone convergence on the interval W<j<=v. Thus D_ν(p,B)/p has a power series in t=1−p with nonnegative measure coefficients e_j. For fixed B the convergence along the subsequence is uniform on every p∈[ε,1], from geometric tail bounds and convergence of each finite threshold count.

In particular D_ν(p0,Zhat)=0 for ANY ONE p0∈(0,1) iff v=W(x) ν-almost surely: every positive jump W<j<=v has positive geometric weight. This is a strict rigidity statement.

Define Δ_p^+(B)=limsup_X(A_X(p,B)−a(p,B)). Since every joint limit is monotone, liminf of the difference is nonnegative. If Δ_p0^+(Zhat)=0 for a single interior probability, every joint limit must be the graph measure (x,W(x))_*μ. Hence the entire joint empirical law converges to the Haar law, including every fixed cylinder and every finite multiplicity threshold, not just the union. It implies zero upper log excess at p=1 for the original system.

Conversely, if the universal assertion of Erdős #25 were true, the [earlier excess/heredity reduction](https://github.com/eliottcassidy2000/math/blob/fd54a559dd4ee85d43db743d515bfed899dee28e/05-knowledge/results/erdos25_excess_heredity_and_thinning_erdos_20261210.md) implies every thinned subfamily has expected logarithmic density equal to its own Haar mass. Bounded convergence over marks then forces Δ_p0^+=0. Thus **the universal question is equivalent to proving just the half-thinning pressure law for all systems**
```
lim_X (1/H_X) Σ_{n<=X} 2^(−V(n)) / n
   = ∫ 2^(−W(x)) dμ(x).
```
Here 2^(−infinity)=0. If this identity fails for one system, reverse Fatou gives positive expected upper discrepancy of its independently half-thinned subfamilies, so at least one has positive upper excess. The earlier heredity construction then supplies an oscillating subfamily of distinct original moduli. No positive excess example has been constructed here.

## 3. Quantitative probability transport

For any fixed cylinder B with mass m>0, set δ = D_ν(p,B)/m in [0,1]. If 0<q<p<1, define α=log(1−q)/log(1−p)∈(0,1). Then
```
(q/p) D_ν(p,B) <= D_ν(q,B) <= m^(1−α) D_ν(p,B)^α.
```
The left inequality follows termwise. For the right, normalize e_j(B)/m to values in [0,1]. The geometric probabilities at p are P_j=p(1−p)^(j−1), and at q are Q_j=q(1−q)^(j−1). The ratio Q_j/P_j increases with j. Among vectors 0<=z_j<=1 with ΣP_j z_j=δ, the largest ΣQ_j z_j is obtained by setting all z_j=1 above one threshold, zero below, with at most one fractional coordinate. An elementary proof subtracts the threshold ratio times ΣP_j z_j: signs select precisely that tail. The upper envelope is piecewise linear through points ((1−p)^k,(1−q)^k), which lie on y=x^α. Concavity bounds the envelope by δ^α. At the geometric breakpoints the inequality is exact for the unconstrained excess-vector model.

For 0<p<q<=1 the elementary opposite-direction bound is D_ν(q,B)<=(q/p)D_ν(p,B); reverse the previous inequalities for a lower bound when q<1. The same inequalities apply to upper excess envelopes Δ_p^+(B) by subsequence compactness (choose the maximizing subsequence on the relevant side). For example p=1/2 and q=1/4 gives exponent log(4/3)/log2, not 1/2. This quantitatively transfers a vanishing soft pressure on any local cylinder to every interior probability. Sharpness here is for vectors bounded by one, not claimed for every actual congruence system.

## 4. The singular end p=0: an exact obstruction

Along a joint limit, taking p↓0 gives
```
lim_{p↓0} D_ν(p,B)
  = ν{x in B,v=infinity} − μ(B intersect {W=infinity}).
```
It measures genuine escape to infinitely many active witnesses. If no such escape occurs, the derivative quotient D_ν(p,B)/p increases as p decreases to zero and tends to ∫_B (v−W) dν, counting only W<infinity and with value +infinity allowed (equivalently Σ_j e_j(B)). Infinite-minus-infinite points contribute zero.

Even when the half-thinning pressure law HOLDS, uniform annealed approximation on all p∈[0,1] by the limiting Haar formula is impossible unless μ(W=infinity)=0. More precisely, under that law,
```
lim_X sup_{0<=p<=1} |A_X(p,B)−a(p,B)| = μ(B intersect {W=infinity}).
```
For any fixed X, A_X(p,B) is continuous at zero with value zero; a(p,B) tends as p↓0 to the displayed Haar infinite-multiplicity mass. Hence the supremum is at least that mass. For p>=ε use the established uniform convergence; for p<ε use monotonicity of each nonnegative function, bounding the difference by max(A_X(ε,B),a(ε,B)), which tends to a(ε,B). Now let ε↓0. This proves the exact limit.

As a simple case, take one zero-residue row at each prime. Haar almost every profinite integer belongs to infinitely many such rows by CRT independence and the divergent prime reciprocal sum, so a(p,Zhat)=1 for every p>0. The original activated family and any fixed positive independent thinning converge to density one in the annealed sense, by the finite-prefix lower bound. But no approximation uniform down to zero can replace finite-prefix Haar mass by its limiting value; the uniform annealed error is one. This explains the role of the finite revealed prefix in the quenched results, rather than indicating an excess counterexample to #25.

## Three archival transfer mechanisms

- [March S116 thermodynamic tournament partition function](https://github.com/eliottcassidy2000/math/commit/f5ee8fa03a0d7f1dcc9a0de058cdbca82c6c8362): the temperature transform encodes an entire histogram, not only the mean. Here the geometric transform of witness-count excess has nonnegative coefficients, so one interior value can certify zero of the entire law.
- [March S20fp rarity and Lorenz metagraph spectrum](https://github.com/eliottcassidy2000/math/commit/735585dd5fe17c041b20e335ebe38921f88a4fc0): the extreme mass rearrangement depends on ordered weights, not just the number of objects. Here the exact likelihood-ratio ordering between two geometric laws gives the sharp fractional-tail interpolation.
- [July S156 Fourier relation-lattice/moment bridge](https://github.com/eliottcassidy2000/math/blob/15b3ac6e88fbeb41f568d5028f7bf5ecdeaddb1b/04-computation/lrc_moment_nullcone_bridge_macmini_S156.py): the product average is organized over a common carrier rather than by falsely treating integer hits independently. Here the compact joint law gives that carrier, and random retention products only occur across distinct rows at a *fixed* integer.

One-scalar multiplicity rigidity and quantitative transfer are unconditional. The remaining open step is the half-thinning pressure law for every single-residue delayed congruence family; these results neither prove it nor supply a counterexample.
