# Actual-prime difference triangles carrying independent left/right p-adic clocks

Continuation of the genuine prime-block obstruction (d89edc…). The real prime theorem can preserve more than a common divisibility factor: named source addresses are recoverable from the valuations of interior absolute-difference cells.

Fix distinct primes p,q (either may be 2), finite desired height H and length L, put m=H+L+1, and take k≥k_m from Banks–Freiberg–Turnage-Butterbaugh [Theorem 1](https://arxiv.org/abs/1311.7003). Choose M even and divisible by all primes ≤k (and by any additional desired common modulus). For each j=1,...,k choose positive integer a_j with
a_j≡p^j mod p^(k+1),
a_j≡q^(k+1-j) mod q^(k+1).
This is possible by CRT, and since each solution is a residue class modulo fixed product, choose its actual height large enough that a_(j+1)>(2m+1)a_j. The shifts b_j=1+M a_j are admissible by the small-prime/large-prime argument in d89edc. Some fixed m of them at indices i₁<...<i_m occur as consecutive primes n+b_(i_j) for infinitely many n.

Let half-gaps G_j=(M/2)(a_(i_(j+1))−a_(i_j)), j=1,...,m−1. For every j, distinct ordered valuations in the CRT construction imply
v_p(G_j)=v_p(M/2)+i_j,
v_q(G_j)=v_q(M/2)+k+1−i_(j+1).
These are respectively strictly increasing and strictly decreasing along the half-gap row. The archimedean growth ratio >2m ensures that every forward signed difference at every available depth is strictly positive (as in the preceding proof). Hence the true absolute-difference row h has cell D^h G_j=Δ^h G_j, with the exact pair of valuations
v_p(D^h G_j)=v_p(M/2)+i_j,
v_q(D^h G_j)=v_q(M/2)+k+1−i_(j+h+1).
Reason: the first binomial endpoint has coefficient ±1 and uniquely smallest p-valuation; the last has coefficient 1 and uniquely smallest q-valuation. All interior coefficients are integers and cannot cancel either unique minimum. Every cell thus reads BOTH its leftmost and rightmost original selected prime address, purely through two distinct local valuations. These are exact simultaneous physical integer quantities, not merely mod-p signs or rank counts.

The entire finite triangle occurs at arbitrarily large actual prime starts with fixed absolute span, so its gaps are eventually smaller than any growing scale. The theorem extends by CRT to arbitrarily many named increasing/decreasing prime clocks, each selecting one endpoint. It does not allow arbitrary prescribed p-adic profiles: minima must come from the selected tuple, and the increasingly huge parameter-dependent fixed cap is essential. Nor does it imply anything about the distinguished leading wall from prime2.

Roots: the user's p^3/p^2qr divisor-board theme (local marks on distinct primes), the prior 1/8 wedge and signed first-hit versus eventual-meeting, and the paired Smith/Frobenius clock gluing. The proof provides an actual-prime demonstration of separated p-adic and archimedean information, directly complementing the peer semisimple joint norm height budget.