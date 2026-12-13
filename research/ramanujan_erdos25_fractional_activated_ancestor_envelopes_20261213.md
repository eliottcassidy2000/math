# Erdős #25: fractional activated envelopes without private tags

**Restricted density criterion, not an unrestricted solution.** Use the [size-activated original formulation](https://www.erdosproblems.com/25) and [formal statement](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/25.lean). The [truncated-sieve manuscript](https://www.ulam.ai/research/erdos25.pdf) separates a finite prefix from late hits. The [fractional whole-screen method](https://github.com/eliottcassidy2000/math/commit/07df69e9173d456fc068dd954731178a74723df5) and [pooled coarse-face budget](https://github.com/eliottcassidy2000/abstract-structures/commit/729adcea9dbd1846ffdd0b1d17357daba63b18d7) price screened late hits on repeated private-tag bodies. The following criterion uses artificial coarser cylinders, rather than restricting the modulus graph.

Let C_i be the forbidden congruence cylinder of modulus m_i, activated at an integer time T_i≥m_i. Let U=∪C_i in the profinite integers, with Haar measure μ. All delays are finite. A fractional activated envelope is a countable list of marked cylinders A with moduli d_A and nonnegative weights w_A such that
```
sum_A w_A/d_A < ∞,
sum_(A : d_A≤m_i) w_A · 1_A ≥ 1 everywhere on each C_i.
```
One need not require d_A|m_i, nor that a single ancestor contain the whole C_i: different marked CRT lifts may supply the covering inequality. For each fixed i there are only finitely many distinct eligible cylinders, so almost-everywhere coverage on C_i is also sufficient (combine duplicate weights; a failed inequality would hold on an open CRT cylinder of positive measure).

**Theorem.** Write E=Σ_A w_A μ(A∖U). For either natural or logarithmic averaging, the activated forbidden union has lower density ≥μ(U) and upper density ≤μ(U)+E. In particular both survivor densities equal the Haar survivor mass if such an envelope exists with E=0, or if a sequence of finite-price envelopes has E→0. No uniform bound on the total prices along a sequence is needed. This replaces repeated-body and tag assumptions with a covering condition, not a proof that arbitrary systems admit such covers.

**Proof.** For a modulus d, a size-activated progression x≥d has its j-th positive hit at least jd. Its ordinary count normalized by X is at most 1/d. Its sum of reciprocal weights divided by H_X is also at most 1/d. Thus the sum of w_A times these counts is uniformly dominated by a summable sequence, even after restriction to any fixed periodic set.

Fix the unactivated forbidden union U_R of the first R rules. After the latest of their activation times, the excess hits are outside U_R. For each such hit x choose one active witness i. Since x≥T_i≥m_i, every eligible ancestor d_A≤m_i is already size-activated. Therefore outside U_R the actual hit indicator is bounded by Σ w_A 1_{x∈A,x≥d_A} restricted to that periodic complement. At fixed R each term has ordinary and logarithmic limit μ(A∖U_R), so dominated convergence bounds the excess by the weighted sum of those measures. Grow R; dominated convergence for Haar measure then gives E. Finite activated prefixes, whose measures tend to μ(U), give the matching lower bound. The two limits do not leave behind a factor depending on the conditioning modulus.

## A concrete antichain with no private tags and divergent reciprocal mass

Choose pairwise different sparse primes q_j with Σ1/q_j<∞. Let P be the primes outside {q_j}; it has divergent reciprocal sum. Fix arbitrary translated residues a_j mod q_j and arbitrary b_(j,p) mod p. For every j and every p∈P take the CRT rule
```
x=a_j mod q_j,  x=b_(j,p) mod p,
```
activated at q_j p or any later finite time. The moduli q_j p are distinct squarefree semiprimes, hence mutually incomparable. The same auxiliary p repeats across all q_j blocks, so is not a private tag. The sum of the reciprocals of rule moduli diverges even for a single fixed j. Yet on the ancestor cylinder A_j=(x=a_j mod q_j), the complements of the p-conditions are independent and their finite products tend to zero, because Σ_{p∈P}1/p diverges. Thus μ(A_j∖U)=0. Take weight 1 on each A_j; the total price Σ1/q_j is finite. The theorem gives both survivor densities, exactly Π_j(1−1/q_j)>0. The translations can vary freely at all marks. This is not limited to the multiples case.

## A barrier for screening only the original cylinders

Deleting contained cylinders inside a screen does *not*, by itself, give the same enlargement. Let M be the globally minimal cylinders with respect to deleting refinements (none is strictly contained in another original cylinder). Every original cylinder lies in one of these: strict containment decreases the positive modulus. Suppose each original rule is retained with probability at least σ>0 and almost surely the screen has a summable reciprocal total after deleting contained cylinders. Every retained member of M survives such deletion. If their deterministic reciprocal sum diverged, its first n weights W_n would tend to infinity. The retained weight Y_n lies in [0,W_n] with E Y_n≥σ W_n, hence Pr(Y_n≥σW_n/2)≥σ/(2−σ). Since Y_n grows in n, the total retained minimal weight would be infinite with positive probability, a contradiction. So the global minima already have summable reciprocal mass. In particular this screened-summability route alone cannot reach the antichain above; the additional coarse cylinders in the envelope are genuinely needed.

**Unrestricted target:** construct these finite-weight, low-overhang envelopes, or a different certificate bounding actual late hits, for arbitrary CRT systems. A cover of small Haar mass that forgets d_A≤m_i does not serve: its outputs can activate after their supposed witness. Likewise an arbitrary measurable envelope is not an effective congruence cover for the counting argument.
