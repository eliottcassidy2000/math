# Odd-prime Gilbreath: an exact shared-address tensor for two neighboring outputs

This extends the [Gilbreath signed fold-source identity](https://github.com/eliottcassidy2000/math/blob/d51ed8bf08e911d91316cacc6ac11d7224351057/research/littlewood-gilbreath-carry-corrected-prime-gap-periods.md) and the [dyadic shared carry bank](https://github.com/eliottcassidy2000/math/blob/d51ed8bf08e911d91316cacc6ac11d7224351057/research/gilbreath_dyadic_mod4_shared_row_carry_exact_budget_20261215.md). The structural input from [Arithmetic tensor geometry](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex) is to count a shared address once, preserving the two contractions that read it. We use the explicit digit decomposition below, not the preprint's asymptotic Euclidean/valuation lower bound, which would require a separate approximation model.

Let `x_0` be a row of integer half-gaps and x_(r+1)(i)=|x_r(i+1)−x_r(i)|. Define `c_r(i)=max(x_r(i)−x_r(i+1),0)` and Δ=S−1, where S shifts the row. At depth H=p^k for odd prime p,

    x_H = (S^H−1)x_0 + 2 Σ_(r=0)^(H−1) Δ^(H−1−r)c_r  (mod p).

Consequently the bulk raw half-gap coordinates disappear modulo p from the *linear* term, but the named fold sources remain. In the independent coordinate read model (the raw c_r entries are supplied separately and no promised relation among them is used), write B=p(p+1)/2 and C=p(p−1)/2. Then:

    number of carry addresses for either output    B^k
    number shared by both neighboring outputs      C(B^k−1)/(B−1)
    number needed to read both                     2B^k−C(B^k−1)/(B−1).

These are exact fixed-coordinate costs in the independent model. They are not a lower bound with arbitrary linear preprocessing, nor a claim that all independent source assignments are achievable in a Gilbreath array of primes. The two aggregate residues suffice if a source can supply them already contracted.

## The tensor and the seam

The folded recurrence is x_(r+1)=Δx_r+2c_r. Iterate it and use (S−1)^(p^k)=S^(p^k)−1 over F_p for the raw term. In the fold row with n=H−1−r, the nonzero coefficient support of an output at i is i+A_n, where A_n consists of the j whose base-p digits are each at most the corresponding digit of n. This is the tensor product of the one-digit lower-triangular support, since expanding (1+z)^n digit by digit mod p gives Lucas's coefficient test. Keep the sign (−1)^(n−j) and the digit binomial weights for the actual contraction. The B^k count is the sum of support sizes over n.

To count the intersection A_n∩(1+A_n), consider an integer j≥1 read by both, so j and j−1 must both pass the digit test. If j has exactly h trailing zero digits, the corresponding lower n digits must all be p−1, since those digits of j−1 are p−1. At the first differing digit j_h≥1 there are C choices for (j_h,n_h). At the k−1−h higher digits the two labels coincide, with B choices per digit. Sum over h to get the overlap. Every coordinate in the union has a nonzero coefficient in at least one output, so altering it alone proves the fixed-read lower bound in the independent model. For p=3,k=1 the counts are six addresses per output, three shared, nine total. A direct digit census checked the formulas for p=3,5,7 and k=1,...,4.

## A joint obstruction on actual consecutive primes

These two windows have exact common span 48, matching prime residues in order mod 12, equal half-gap residues in order mod 6, and the same count (2,1,1) of strictly negative comparisons in each of the three fold rows. But their neighboring depth-three outputs disagree modulo 3 at exactly one position.

    primes 4591 4597 4603 4621 4637 4639
       raw 3 3 9 8 1
       row   0 6 1 7
       row     6 5 6
       row       1 1

    primes 9103 9109 9127 9133 9137 9151
       raw 3 9 3 2 7
       row   6 6 1 5
       row     0 5 4
       row       5 1

The raw endpoint contraction is (2,1) mod 3 in both. The shared fold tensor produces aggregate carry (1,0) in the first window and (0,0) in the second. Source arrays in row order are ((0,0,1,7),(0,5,0),(1,0)) and ((0,6,1,0),(0,5,0),(0,1)). Thus a count of signs, even supplied at each row, does not substitute for their addresses or the values there. Trial division of every integer in the two closed intervals verifies consecutiveness.

The [braid/tensor concordance](https://github.com/eliottcassidy2000/math/blob/d51ed8bf08e911d91316cacc6ac11d7224351057/research/braid-transport-arithmetic-tensor-geometry-archive-concordance.md) separates registered transport from a summed endpoint; here we retain an actual shared comparison address. The [half-residue Rule 90 lemma](https://github.com/eliottcassidy2000/math/blob/d51ed8bf08e911d91316cacc6ac11d7224351057/research/gilbreath-rule90-half-residue-gate-carry.md) is the two-adic counterpart; the odd-prime bulk is different because the factor 2 is invertible. Finally the [acyclic relay endpoint theorem](https://github.com/eliottcassidy2000/math/blob/cd240807e4c209be9211e60f0885b82ff41d8f46/research/euler-relay-network-all-endpoint-ideals.md) retains the best path valuation, whereas here signed paths with common address add and may cancel. A uniform bound on actual-prime runs still needs prime adjacency or magnitude information not supplied by these residue contractions. This is an interior finite obstruction, not the prime-2 wall or a proof of the conjecture.
