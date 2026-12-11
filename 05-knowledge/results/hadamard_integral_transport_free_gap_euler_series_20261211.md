# Exactly which Euler factors stay free after split-cut transport

Fix a finite bank of integral unimodular operators in one marked split frame. At level N use diagonal cut lattices d_1=1 | d_2 | ⋯ | d_r | N. Let a_i=d_(i+1)/d_i for 1≤i<r and a_0=N/d_r. The marked largest endomorphism minimum is H=d_r, as in the [path-gcd theorem](https://github.com/eliottcassidy2000/math/blob/b93f9808ffb110d92c69e9c1aa7dca5950d8597a/05-knowledge/results/hadamard_integral_transport_path_gcd_uniform_height_20261211.md).

A nonzero entry at j→i with i>j imposes exactly ∏_(j≤k<i) a_k | |entry|. Backward and diagonal entries are automatic. Call a gap k covered if one such constraint crosses it. Each covered a_k divides the gcd of the crossing entries, and every uncovered a_k is free, even with all primes present. Let B be the finite set of covered packets satisfying the interval divisibilities, and U the set of uncovered gaps. Define H_B as the product of the covered coordinates of a packet.

**Exact independent-weight series.** Mark a gap by exponent t_i. The series of all preserved lattices by level and by the marked gaps factors as

    Σ N^(-s) ∏_(i≥1) a_i^(-t_i)
    = ζ(s) · ∏_(i∈U) ζ(s+t_i) · Σ_(b∈B) ∏_(i∉U, i≥1) b_i^(-s-t_i).

This follows from independent choices of one unused factor a_0 and the uncovered gap factors, with the covered coordinates summed jointly. In particular setting the t_i to one t gives the exact bivariate level/height ledger. The reduction does not turn a finite overlap constraint into independent Euler coordinates; for example two crossing products can share one covered gap. Factoring by primes instead of by gaps does still work within the finite polynomial.

## Sharp counting consequences

Write f=|U|. The number of preserved lattices at a level N is

    Σ_(b∈B, H_B|N) d_(f+1)(N/H_B),

where d_k counts ordered factorizations into k positive integers. The summatory count through X is asymptotic to

    [Σ_(b∈B) 1/H_B] · X(log X)^f / f! .

For completeness, summing the divisor recursion d_(k+1)=1*d_k and comparing Σ_(n≤X) (log(X/n))^(k−1)/n with its integral proves the fixed-k leading term inductively, starting from floor(X). The error is O_k(X(log X)^(k−2)) for k≥2, with log(2X) in place of log X in bounded ranges. The finite packet sum preserves the leading term.

If all gaps are covered then the count at level N is periodic with **least period D_r**, the path-gcd height without a level cap. Indeed every possible H divides D_r and D_r itself occurs. The ordinary level-count generating function is the sum of c_H z^H/(1−z^H), with c_H>0 on represented heights; at a primitive D_r-th root only the H=D_r term has a pole. Hence a smaller period is impossible. (The D_r=1 case is constant.) A gap is uncovered precisely when its prefix cut has no forward transport edge. With all backward unit edges present, all gaps are covered exactly when r is reachable from 1. The disappearance of the final free gap therefore simultaneously gives a uniform marked height, a bounded periodic level count, and removal of the last nonneutral zeta factor.

**Rank-four illustration.** For the shears I+12E_31 and I+18E_42, the two constraints are a_1 a_2 | 12 and a_2 a_3 | 18. The middle gap ranges over 1,2,3,6, contributing 36,12,12,4 choices of the exterior pair respectively. That is exactly 64 covered packets. The largest H is 216, also the path product 12·18 via the backward unit middle edge, and the level count has exact period 216. Here all three active factors are transport-bounded, but the one unused factor still ranges freely.

This computes the conductor-like ledger of a fixed marked split model. It does not identify arithmetic Frobenius or give an absolute height bound beyond that model.

Replay: `03-artifacts/scripts/hadamard_integral_transport_free_gap_euler_replay_20261211.js`.
