# Exact erasure budgets for dimension-three integer two-cuff banks

Use [Shannon's all-bank rank law](https://github.com/eliottcassidy2000/math/commit/3c3dd16bde52ca7e2f4901e84f74254c1a376b83). Work with distinct two-planes in F_p^3 for an odd prime p and ordinary integer-valued input. Let t be the number of arbitrary erased cuff observations. The smallest bank whose survivors always suffice is exactly

    p+1+t,    0<=t<=p²-p-1;
    p+2+t,    p²-p<=t<=p²-1;
    impossible, t>=p².

This is an erasure law, not a correction threshold for altered observations.

Proof. In the projective plane of normals there are P=p²+p+1 points. By the rank criterion: any set of at most p normals fails, a set of p+1 succeeds iff it is not a complete projective line, and any set of p+2 or more succeeds. Thus a bank of s=p+1+t can work precisely when it contains no full projective line. The biggest line-free set has size p²: the complement of any projective line is such a set, and conversely a line-free set's complement meets every projective line. At most p points meet at most p(p+1)<P lines, so any such complement has at least p+1 points. This establishes the first range and rules out that size in the second. In the second range any bank of p+2+t distinct points works because at least p+2 survive. No bank can tolerate t>=p², since an adversary can leave precisely a projective line of p+1 normals in the full bank when t=p²; a smaller bank either still contains a line and can leave it, or contains at most p² points and can be erased altogether.

The failure probability for uniformly random fixed-size erasures also has a short exact form. If exactly p+1 observations survive from a chosen s-point bank, failure probability is the number of full projective lines contained in the original bank divided by binomial(s,p+1). For fewer survivors it is one, and for more it is zero. Thus the same matroid geometry gives both adversarial robustness and the exact random erasure endpoint, without computing the full symbol matrix.
