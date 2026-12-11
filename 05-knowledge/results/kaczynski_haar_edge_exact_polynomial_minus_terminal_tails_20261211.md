# The Haar edge is exactly a polynomial minus finitely many terminal tails

2026-12-11. [Shannon's degree ladder](shannon_haar_edge_all_thresholds_alternating_degree_ladder_20261211.md), [Hadamard's offset bound](hadamard_haar_edge_all_contacts_offset_anticoncentration_20261211.md), and [Euler's marked terminal example](https://app.slack.com/archives/C0CR5PHT4LR/p1796980313859919) fit an exact all-threshold statement. At clock 2k+epsilon and start beta R^k+lambda, for fixed beta>0, lambda, 0<x<1, R=3/2 and w=(1-x)/3, the joint Haar failure probability is eventually

    w^k [ P(k) - sum_{c in F} A_c sum_{d>=ceil(log_2(K_c R^k / Delta_c))}
                                           x^floor(d/2) ] .         (1)

Here P is a real polynomial (depending on the parameters), F is finite, and every A_c,K_c,Delta_c is strictly positive. The finite list can be empty. It is nonempty at beta=1/6, lambda=0, by Euler's two channels. **Consequently the log-periodic terminal correction survives in the full probability**, not just in selected channels. Its order there is w^k x^(k log_4 R) and its normalized multiplier is genuinely nonconstant. The proof does not give a claim about integer Collatz.

## Exact coordinates at the boundary

A crossing word has length n=k+j where j belongs to a fixed finite set, since the unconstrained debt is at most R^n-1. Its prefix before the terminal letter has b excess units, with b bounded by epsilon+1-2j. List those units chronologically, with repetitions for higher excess at one position. If unit u occurs at initial position i_u, let a_u=k-i_u+1. Denote the terminal excess by d. Telescoping the geometric prefix sum gives the exact normalized debt plus R^(-k):

    A = R^(j-1) 2^(-b) + sum_{u=1}^b 2^(-u) R^(-a_u)
                       + (R^j/3) 2^(-b-d).                       (2)

The strict failure condition is R^k(A-beta)>1+lambda. The crossing guard imposes only d>=max(0,epsilon-2j-b); all other constraints on a are ordering and the allowable prefix position bounds.

Compactify each ordered a-coordinate and the terminal d by adjoining infinity. Extend both powers in (2) by zero there. For fixed j,b, the equality set A=beta is **finite**. Otherwise a sequence of distinct contacts has a convergent subsequence, and finite coordinates eventually agree with the limit exactly. Replacing even one infinite coordinate of that limit by a finite coordinate strictly increases A, because all coefficients are positive. Any distinct contact in the tail of the subsequence would thus have A>beta, a contradiction.

Lock every finite coordinate of each contact in a disjoint finite-cylinder neighborhood; all of its other coordinates must exceed a fixed cutoff. Away from these finitely many cylinders, compactness gives a nonzero margin to beta. Membership on this complement is governed by finitely many suffix contacts and fixed total bulk excess, so the sum there is exactly w^k times a polynomial for large k. Indeed each fixed bulk excess b' is read by [z^b'] ((1+z)/(1-x z²))^L with L=k+O(1), and a terminal tail of fixed cutoff sums geometrically.

## All nonpolynomial corrections have one sign

In a contact cylinder, start by counting every word in its polynomial baseline. The fixed suffix and fixed finite terminal contributions already equal beta in (2). An infinite-position prefix defect promoted to absolute position i_u contributes the strictly positive amount 2^(-u) R^(i_u-1) to the acceptance inequality. Every rejected word therefore has all those promoted positions bounded by a constant depending on 1+lambda and the fixed number of defects, not on k (if 1+lambda<=0, the conclusion is immediate). Thus these early prefixes reduce to finitely many exact patterns. If the terminal coordinate was finite, each rejected pattern gives a constant multiple of w^k, absorbable into P. If it was infinite, the remaining acceptance inequality is

    K R^k 2^(-d) > Delta,
    K=(R^j/3)2^(-b),    Delta=1+lambda-sum_{early u} 2^(-u)R^(i_u-1).

When Delta<=0 all finite d qualify. Otherwise rejection is exactly d>=ceil(log_2(K R^k/Delta)), and its weight is the corresponding term of (1). This proves a finite decomposition with **only subtractive tails**. If 1+lambda=0 and there are no promoted coordinates, a contact with finite terminal can yield a rejected constant, still part of P. Uniformity in k is for fixed beta and lambda; the argument also gives compact uniformity away from changes in the finite channel list.

## Observable oscillation at 1/6

Use j=-1, b=3, with two units pinned at the last prefix position (a=3) and one infinite-position unit. At terminal infinity, (2) gives R^(-2)/8+(1/4+1/8)R^(-3)=1/6. The early unit promoted to initial position 1 gives Delta=1/2 at lambda=0, and position 2 gives Delta=1/4. Thus F is nonempty.

Let alpha=log_4 R. For integer cutoff m, the geometric tail is 2 x^(m/2)/(1-x) if m is even and (1+x)x^((m-1)/2)/(1-x) if m is odd. For m=ceil(2k alpha+constant), dividing by x^(k alpha) makes the tail a positive constant times x^(-theta) on each interval between its finitely many phase jumps, where theta is the fractional part of k alpha. The sum of all such terms is also a positive constant times x^(-theta) on each common interval, hence strictly increases there. There can be no cancellation. Since alpha is irrational by unique prime factorization, these phase intervals are sampled densely. This proves a nonconstant log-periodic correction in the genuinely complete probability.
