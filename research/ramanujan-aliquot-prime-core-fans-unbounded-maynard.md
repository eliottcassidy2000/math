# Aliquot prime-core fans are unbounded unconditionally

The [marked fan and non-gluing example](https://github.com/eliottcassidy2000/math/blob/79f22f0cceb0b9941b650242918dde5d79d622cf/research/aliquot-prime-core-pairwise-joins-do-not-glue.md) gives the right linear forms. Its specified-all-exponents problem is prime-tuples-like, but unbounded fan size is a strictly weaker quantifier and follows from an existing theorem.

**Theorem.** Let S be any infinite set of positive exponents and fix integers r,h>=1. There are infinitely many even targets N with v2(N)=h and at least r distinct odd-prime-core one-step preimages 2^a p with a in S. Moreover the same r-element subset of S can be taken for infinitely many targets. The subset is not prescribed in advance.

**Proof.** For an odd prime p, the guarded aliquot formula is s(2^a p)=(p+2)(2^a−1)+1. Choose K distinct exponents a from S, set d_a=2^a−1 and L=lcm d_a. Take t=t0+2^(h+1)u with L*t0 ≡ 2^h−1 mod 2^(h+1), which is soluble since L is odd. Set N=1+Lt. Then v2(N)=h and the candidate cores are the distinct affine forms

    P_a(u) = (L/d_a)(t0+2^(h+1)u)−2.

This family is admissible. At 2 they are all odd. At any odd prime ell, u can be chosen so t≡0 mod ell, making every form −2 mod ell. The slopes are positive and the forms are not proportional: before the common affine change of variable they have the same nonzero constant and distinct slopes.

Use [Maynard, *Dense clusters of primes in subsets*, Theorem 3.4](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/B49458BB98CB2D9C93ACF3BB09B4B08D/S0010437X16007296a.pdf/dense_clusters_of_primes_in_subsets.pdf). For the required r choose its fixed K; the coefficients above, while potentially large, are fixed. For all sufficiently large x they satisfy the stated coefficient bounds, and interval length y=x satisfies the length hypothesis, for example with epsilon=1/12. The theorem gives infinitely many u for which at least r forms are prime. They are positive and distinct for sufficiently large u, and each contributes an exact aliquot preimage to the same N. The finite number of r-subsets means some fixed subset recurs infinitely often. This proves the theorem.

Since the sources are even and the target is even, each has an immediate ordinary Collatz descent as a separate receipt. Exact valuations can be marked independently of the existence of the fan; this does not make the aliquot edge itself a Collatz step. For two specified exponents, both prescribed prime forms still need a two-form result in general, and this argument does not show that every prescribed pair or every prescribed finite set occurs. Pairwise non-gluing remains a separate phenomenon.
