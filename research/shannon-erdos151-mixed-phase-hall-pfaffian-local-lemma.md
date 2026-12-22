# Erdős #151: mixed-scale phase selector via Hall/Pfaffian cores and asymmetric local lemma
A direct higher-page sufficient criterion, complementary to the all-three-page and four-page-light results. It does not assume a global 2-color selector exists. Begin with the exact signed projected heavy NAE system from light-tree elimination (see the team's notes). Tautologies removed, repeated equal literals collapsed.

## Retain and solve the highly coupled short constraints
Choose ANY subfamily S of clauses whose incidence components are known satisfiable (e.g. strict Hall, actual cubic triangle cores by Hadamard/Heawood, closed quartic signed components by the Pfaffian minimum-degree theorem). Solve each component independently, selecting one actual assignment. Include variables absent from S as singleton components. Keep exactly one free phase bit per component, applying global complement to all its literals. Every assignment of these phase bits preserves all constraints in S. This is a conservative quotient, not an assertion that every solution of S is represented by these phases.

Read each remaining clause in the retained phase coordinates. If opposite signed phase occurrences appear, discard the clause as automatically satisfied. Otherwise collapse repeated identical phase literals; let k_C be the number of distinct phase names. A length-zero/one remaining clause cannot be solved by this particular template and is not silently ignored.

## Nonlinear, actual-incidence tariff on the remaining clauses
For k_C>=3 define q_C=2^(1-k_C), x_C=2q_C. Under independent fair phase bits, the event that clause C is monochromatic has probability q_C exactly, regardless of signs. Its dependency neighbors are precisely included among remaining clauses D sharing a phase name, not original variable occurrence counts. Assume the following rational test for every remaining clause C:
    product_{D≠C : D shares a phase with C} (1-2q_D) >= 1/2.
Then q_C <= x_C product_{D neighbor C} (1-x_D); the asymmetric Lovasz local lemma gives a common satisfying phase assignment. Every short clause remains satisfied and all projected constraints reconstruct back through the light-tree elimination. Moser–Tardos resampling uses only those independent phase bits and has expected at most sum_C x_C/(1-x_C) <= #remaining clauses resamplings. This is a constructive sufficient certificate, not the full problem. Standard local-lemma hypotheses are exactly the independent base phases and disjoint variable-set event independence.

A convenient local load version uses
    L_p = sum_{C contains p} -log(1-2^(2-k_C)).
Then sum_{p contains in C}[L_p + log(1-2^(2-k_C))] <= log 2 suffices; this overcounts repeated dependency neighbors and so is safe. Equivalently one may compare rational products directly, without logs.

For all remaining clauses of equal length k and each phase used at most d times, the exact simple test is
    (1-2^(2-k))^(k(d-1)) >= 1/2.
In particular k=16 permits d=710 (check the exact integer power condition; d<=710 is more than the single-stage Hall cap16). For variable lengths, large clauses pay exponentially less than short ones; artificial high *original* edge use does not itself prevent a selector. Long clauses which couple many independent short components are now inexpensive.

As another exact option, symmetric LLL optimized at x=1/(D+1), D=k(d-1), gives
    2^(1-k) <= (D/(D+1))^D/(D+1).
This improves the equal-length tariff further but does not capture heterogeneous loads as conveniently.

## Why this is useful for #151
The projected short system may contain high-connected local structures where a direct LLL over every original triangle cannot pass, while their exact Hall/Pfaffian solutions cost one freely orientable phase each. Conversely the residual long boundary system can violate global Hall by arbitrarily large occurrence counts, while its exponential error tariff still passes. Combining them means neither method pays twice for the same local constraint. This is especially relevant to sparse high-use boundary families: choose S to preserve highly correlated physical motifs and only randomize over the remaining independent components.

The test is invariant under global complement of any solved component. It is not invariant under changing its internal satisfying assignment: that can change whether a projected long clause collapses or contains complementary literals, so an adaptive compiler can choose templates to reduce the actual loads. No general proof of finding optimal templates is asserted.

Primary local-lemma/algorithm source: Moser and Tardos, A constructive proof of the general Lovasz local lemma (JACM 2010, https://arxiv.org/abs/0903.0544). Peer inputs: signed Hall and even circuits from Neményi, exact light-tree projection, Hadamard's 3-page Heawood veto, and our 4-page signed Pfaffian theorem.

## Polarity-sensitive refinement: 1420 uses rather than 710 at length 16
Split each monochromatic-clause bad event into two ATOMIC events, assigning all its signed phases to 0 or all to 1. Each has probability 2^(-k_C), not twice that. Join two atomic events only when they conflict on the value of a shared phase. This is a lopsided dependency graph, with a short coupling proof: conditioning on a chosen atomic event A amounts to overwriting its named coordinates with the prescribed bits. Every other event COMPATIBLE with A that was true before remains true after overwriting, coordinate by coordinate. Thus avoidance of any set of non-neighbors becomes no more likely under A, and Bayes gives the required conditional upper bound on P(A). No independence assumption about compatible events is used.

Set x_A=2^(1-k_C) for either atom of clause C. If for every atomic A the product of (1-x_B) over its conflicting neighbors is >=1/2, lopsided LLL gives a coloring. Two clauses sharing phases with consistent relative literal signs create only ONE conflicting atom B per choice of A, even if they share many phases. If relative signs disagree between shared phases, both atoms conflict and must be charged. Include the opposite atom of A's own clause. This is an exact signed overlap tariff instead of double-counting all overlaps.

For distinct-phase k-clauses with at most one shared phase per pair (or consistent relative signs) and phase-use bound d, there are <=1+k(d-1) conflicting atom neighbors. At k=16, d=1420 passes exactly: 2*32767^22705 >= 32768^22705, a literal integer comparison. This doubles the previous 710 guaranteed uses. No assertion that the standard all-neighbor Moser–Tardos runtime remains unchanged in the lopsided variant; its existence conclusion follows directly from the coupling and the lopsided local lemma. The phase-template choice can now also optimize sign consistency, not only count of distinct phases.
