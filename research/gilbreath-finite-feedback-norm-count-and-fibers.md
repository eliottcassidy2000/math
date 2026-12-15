# Exact finite-feedback norms: density and inverse fibers

By the [reciprocal-factor criterion](https://github.com/eliottcassidy2000/each-problem/blob/2e5892a49a72fd7532e4b756b7077a100b765459/gilbreath/finite-memory-feedback-norm-reciprocal-factor-test.md), P(u) with P(0)=1 is a norm iff each self-reciprocal irreducible in z^deg(P)P(z+z^-1) occurs evenly. Write χ(P)=(-1)^([u]P), and call an irreducible f≠u inert if χ(f)=-1. Then the exact-norm counts a_n in degree n obey

    Σ a_n X^n = (1-X)/sqrt(1-2X) · ∏_{f inert}(1-X^(2 deg f))^(-1/2).

**Proof.** For α a root of degree d of f, the lifted equation z²+αz+1=0 splits over F_(2^d) iff Tr(α^(-2))=0, by the image of x²+x. This trace equals Tr(α^-1)=[u]f. In the split case the two reciprocal roots each have degree d and are in different orbits: a Frobenius taking one to its reciprocal would fix α and hence fix both roots. In the inert case the lift is irreducible of degree 2d and self-reciprocal. Thus P is admissible exactly when each inert multiplicity is even.

The series Z for all monic constant-one polynomials is (1-X)/(1-2X); the χ-series L is 1-X because the linear bit is free in degree at least two. χ is multiplicative. The square of the admissible series has Euler factors of ZL, with one extra (1-X^(2 deg f))^-1 for each inert f. This gives the formula. The inert product is analytic in |X|<2^(-1/2) by bounding the number of degree-d irreducibles by 2^d. Convolving with the central binomial series gives a_n~(K/2)2^n/sqrt(πn), with K=∏_{f inert}(1-4^(-deg f))^(-1/2); the analytic coefficients decay exponentially after rescaling at X=1/2. Hence the fraction of degree-n targets attained is asymptotic to K/sqrt(πn).

**Shortest laws.** For each split f appearing m_f times, distribute m_f occurrences between its two reciprocal lifts. Inert exponents are forced. Therefore there are exactly ∏_{f split}(m_f+1) shortest laws, and (B-n+1) times this many of degree ≤B for B≥n, since multiplication by z^e is the only extra freedom. Enumerating reduced feedback polynomials through degree 15 gave counts 1,0,1,1,3,4,9,15,31,55,109,203,397,754,1468,2823. This does not predict actual consecutive-prime carry words.
