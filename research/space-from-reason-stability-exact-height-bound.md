# Quantitative Stability: a marked algebraic-height bound and sharp dyadic coefficient

The formal Appendix of [Space From Reason Alone](https://hexagonmath.org/pdf/2612.05419v1), especially §20 and Lemma 20, uses Stability to get an Archimedean finite crossing by repeatedly halving the subject's contribution. It does not specify how many halvings are needed. The following bound in a fixed algebraic Gram frame gives a concrete arithmetic version of the requested separation budget.

Let all Gram entries of the original finite label set lie in a real embedded number field K of degree D. Scale them by a single positive integer so that every entry is an algebraic integer (all comparisons are unchanged). Let B>=1 bound the absolute values of all conjugates of every entry of this **same** Gram matrix. Suppose a permissible strict comparison at P prefers X to Y, with all three lists having depth at most h. Form Y_k=(1-2^-k)Y+2^-k P as in the paper's Stability rule. Then the strict comparison P prefers X to Y_k is guaranteed for every permissible k satisfying

    k > 2D h + D log₂(8B).

This bound is independent of the number of labels because the displacement coefficient vectors each have l1 norm at most two.

## Proof

Write H=2^h. Let L_X=q(X-P), L_Y=q(Y-P) be the squared distances in this Gram frame, so 0<=L_X<L_Y. Their difference Δ=L_Y-L_X is positive. Multiplying by H² gives a nonzero algebraic integer A. In every embedding its absolute value is at most 8BH²: the integer numerator of each displacement has l1 norm at most 2H, and a quadratic form with entries bounded by B has magnitude at most B times the square of that norm. The field norm of A is a nonzero rational integer of absolute value at least one. Thus in the chosen embedding

    Δ >= (8B)^(-(D-1)) H^(-2D).

Also L_Y<=4B. The new squared distance is exactly (1-2^-k)² L_Y. The loss is (2^(1-k)-2^-2k)L_Y < 8B·2^-k. If 8B·2^-k < Δ the original strict preference has returned. Combining the inequalities gives the stated bound. More exactly, the required threshold is 2^-k < 1-sqrt(L_X/L_Y). Any syntactic repetition causing an unavailable comparison can occur for at most finitely many k: Y_k differs from P and Y, and if it equals the fixed X list this happens at most once. For strict k satisfying the estimate the mark cannot coincide with X, so the three lists are distinct. The original representatives remain available because Y_k contains Y's support.

The result explicitly uses one integral frame at all scales and the product of conjugate sizes. A norm of each separately optimized chart would not justify the uniform bound.

## Sharp dyadic coefficient already over Q

Use the three labels O=(0,0), A=(1,0), B=(1,1) with integral Gram data. Let P=O, X=A and Y=(1-1/H)A+B/H, a depth-h list (h>=1). Then L_X=1, L_Y=1+H^-2. The comparison is permissible with representatives O,A,B. The exact crossing criterion is

    2^-k < 1-1/sqrt(1+H^-2).

For H>=1 the right-hand value lies strictly between 1/(4H²) and 1/(2H²). Thus k=2h+1 still fails, while k=2h+2 succeeds, and the first returning preference is **exactly 2h+2**. The coefficient 2 in the rational upper bound is therefore optimal, not an artifact of a crude norm estimate. The repeated-halving construction is a legitimate first-crossing geometry with a fixed affine anchor; it is an analogy for the (+1) accumulation budget in Collatz, but it does not produce a decreasing Collatz height.

This complements the earlier [finite negative Gram witness](https://github.com/eliottcassidy2000/math/blob/ebaab2ac6e104aa8002df435e33e98dca2f1c0f9/research/space-from-reason-ordinal-dyadic-gram-depth.md), [finite rank ceiling tie cost](https://github.com/eliottcassidy2000/math/blob/72812cda8386b9c90fc09b0164628e09e69e5e8c/research/space-from-reason-exact-affine-rank-ceiling-tie-budget.md) and the absolute-shtuka marked-lift program. Here the missing quantitative ingredient can be supplied explicitly because the numerical Gram frame has finite algebraic height; in an arbitrary real ordinal model there is no such fixed height, so a uniform bound of this type does not follow from qualitative Stability alone.
