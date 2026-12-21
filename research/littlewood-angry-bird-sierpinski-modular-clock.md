# Which modular clocks survive the Catalan-weighted Sierpiński shear?

Joint derivation with the parallel source-reading pass; 2026-12-21.

Noah Snyder's [The Angry Bird](https://hexagonmath.org/pdf/2612.03566v1), Theorems 3.2–3.3, obtains invariant-space dimensions from a return-walk series on the tree of triangles. Here we use only the resulting generating function, not the computer-checked planar algebra relations. Write C(w)=1+w C(w)^2 for the Catalan series and put

    A_b(t) = 1/(1-t² C(t+b t²)),    b in Z.

b=1 is the paper. For b≥0 the replacement gives b choices for each of the second kind of step in the underlying coefficient calculation; negative b is a signed formal deformation.

## Result

For every integer b and M>1, the coefficients of A_b are eventually periodic modulo M **if and only if every prime of M divides b+1** (all primes divide zero). For odd b the exact eventual periods modulo 2^r are

    r=1: 3;
    r≥2: 6 · 2^max(0, r−1−v₂(b−1)),  where v₂(0)=∞.

In particular b=1 has no eventual period modulo any odd prime, but stabilizes to an alternating 3-step clock at *every* 2-adic precision. Changing b from 1 to 3 leaves the entire first parity tape unchanged while giving periods 6,12,24,... at higher precision. The b=−1 specialization is (1−t)/(1−t−t²), recovering the signed Fibonacci endpoint.

## Proof

Write P_b=(1+bt)C(t+b t²). Rationalizing against the other quadratic root and completing the square give the two formal identities

    A_b = [1+(b−1)t+t² P_b]/[1+(b−1)t+t³],
    P_b = 1 + (b+1)t/(1−2t) · C((b+1)t²/(1−2t)²).

For odd p with p|(b+1), the second identity truncates the Catalan sum modulo p^r, leaving a rational function with denominator a product of powers of (1−2t) and 1+(b−1)t+t³. The recurrence is finite state, so eventual periodicity follows. For p odd not dividing b+1, rationality of A_b over F_p would imply rationality of C(t+b t²). Its quadratic discriminant 1−4t−4bt² has simple roots (if b=0 mod p the polynomial is linear), hence is not a square in F_p(t). Eventual periodicity would imply rationality. At p=2 and even b, rationality would instead imply that y=tC(t) solves y²+y=t rationally, impossible by the odd pole order at infinity. CRT combines the prime powers.

For b odd the term with Catalan index k in coefficient [t^d]P_b is
     
    Cat_k · (b+1)^(k+1) · 2^(d−2k−1) · binom(d−1,2k),   0≤2k≤d−1.

Thus v₂([t^d]P_b)≥ceil((d+1)/2) for d≥1, and P_b becomes a polynomial modulo each 2^r. An elementary Lucas proof of the first layer is especially revealing: C(w) modulo 2 is the sum of w^(2^j−1); the j-th term after substitution covers the whole band of exponents 2^j−1 through 2^(j+1)−2 exactly once. Thus P_b=1 and A_b=(1+t²)/(1+t³) modulo 2. This tape is F_(n+2) mod 2.

Set c=b−1 and D=1+ct+t³. For higher precision work in Z₂[t]/D. Modulo 2, D=(1+t)(1+t+t²); the coprime factors lift by Hensel to a linear and a quadratic factor. The numerator of A_b modulo 2 is 1+t² and is invertible on the quadratic summand. Consequently every eventual period T must make t^T=1 on that summand modulo 2^r (multiply the periodic sequence by 1−t^T and use divisibility by the denominator there). Conversely, t^T=1 on the entire quotient suffices.

Since t³=−1−ct, the element t³−1 has valuation 1 on the quadratic summand: if v₂(c)=1, its quotient by 2 reduces to 1+t there. If c≠0, t⁶−1=2ct+c²t² has valuation at least v₂(c)+1 on the whole ring and exactly that on the quadratic summand (if v₂(c)=1 the reduced test is t+t²=1). Squaring thereafter raises the valuation by one, since the initial valuation is at least 2; odd powers cannot increase it. The mod-2 order on the quadratic summand is three. These upper and lower order bounds coincide and give the formula. If c=0, t³=−1 exactly, which establishes the period-six case directly.

For b=1 and r≥2, P_1 has degree ≤2r−3 mod 2^r. Thus a_n+a_(n−3)=0 mod 2^r at n≥2r. At degree d=2r−3, only the term k=r−2 can contribute to P_1 mod 2^r, and its contribution is 2^(r−1)Cat_(r−2). Therefore that threshold is sharp whenever r−1 is a power of two.

## Archive bridges and replay

- The [shallow Pascal Fibonacci diagonal](https://github.com/eliottcassidy2000/math/blob/ee601c9f503fcb066c8493fa3b0a25152cb930f9/04-computation/fibonacci_shifted_pascal_deathstar_S61.py) reappears with Catalan weights: [t^n]C(t+bt²)=Σ_k Cat_(n−k) binom(n−k,k)b^k. The Lucas bands are the parity shadow of this sheared row.
- The [phase-colored Pascal staircase](https://github.com/eliottcassidy2000/math/blob/ee601c9f503fcb066c8493fa3b0a25152cb930f9/research/gauss_pascal_sierpinski_phase_staircases_spheroids_20261214.md) retains the spatial Rule 90 mask and overlays the seven Selfridge clocks. Here the band sum removes spatial data and retains a parity word. The [172 signed guards for the fixed Sierpiński multiplier](https://github.com/eliottcassidy2000/math/blob/ee601c9f503fcb066c8493fa3b0a25152cb930f9/research/sierpinski-78557-172-signed-guards.md) likewise keeps signed lifts precisely because a modular period alone forgets the guards. No Sierpiński-number minimum or prime adjacency claim follows.

Independent modular replay: compute the Catalan composition via C=1+(t+bt²)C² and A=1+t² C A to degree 900. For b in {−17,−9,−7,−5,−3,−1,1,3,5,7,9,13,17,33,65}, precision r=1..8 passed 100,251 predicted tail comparisons starting at 2r+3 and rejected all 732 proper divisor periods tested on the last full period preceding the last one. The algebra above gives the result without a cutoff.