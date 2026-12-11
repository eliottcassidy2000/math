# Marked squarefree-divisor restriction preserves the single cubic theta shell

2026-12-11 · overnight GRH checkpoint. This solves the one marked-divisor test from the shifted Gram note for the discriminant −23 signed coefficients. It permits an exact *linear combination* of such marked rows, but does not bound their coherent sum with Möbius/Vaughan coefficients or a fixed prime Type II variable.

Use a(n), w, W, Y_d, N_d, u_d and η(s,d) from [the all-moduli note](grh_s3_all_moduli_ramified_dual_lattice_variance_20261211.md). Let ψ be the quadratic character of discriminant −23, let r be squarefree and coprime to 23, and let (r,Q)=1. Define the restriction and transformed coefficient

    T_r(s/d)=Σ_(r|n) a(n)w(n/X)e_d(sn),
    B_r(n)= [∏_(p|r) (p a(p) V_p−ψ(p))]a(n),     (V_p a)(n)=a(n/p),

taking a(noninteger)=0 and d|Q. Then the exact transform, at every primitive fraction s/d, is

    T_r(s/d) = η(s,d) · [2X/(r²√N_d d)]
               Σ_(n≥1) B_r(n) W(n/(r²Y_d))
                          e_d(−u_d (r²s)^(-1) n).

In particular, even after marking r, all summands share **one** additive phase and the same ramified lattice. If p|r is inert, a(p)=0 and its factor in B_r is the identity; on the physical side the restriction p|n then actually forces p²|n for nonzero coefficients. No uniformity in X,Q,r is lost in the identity.

## Exact transformation

At each good prime the coefficient is multiplicative and satisfies a(pn)=a(p)a(n)−ψ(p)a(n/p), by its local degree-two characteristic polynomial. For a rectangular iteration over p|r this gives

    a(rm)=Σ_(e|r) c_e a(m/e),
    c_e=∏_(p|r,p∤e) a(p) ∏_(p|e)(−ψ(p)).
    
Write m=e k in each term of T_r, so physical scale is re and additive twist is (re)s. Apply the earlier Poisson transform with X/(re), hence dual cutoff reY_d. We need the phase ratio through ramification:

    η(bs,d)/η(s,d)= 1 for 23∤d,  and (b|23) for 23|d,    (b,d)=1.       (*)

Indeed η is the phase of the common quadratic Gauss sum of q₀=x²+xy+6y². At odd primes complete the square as (x+y/2)²+(23/4)y². At an unramified odd prime the two scalar Gauss factors have equal conductor exponents and their unit quadratic twists cancel. At 23 one exponent is exactly one smaller, which leaves precisely the Legendre symbol of b. These statements follow also by the scalar Gauss recursion G(s;p^j)=pG(s;p^(j−2)) for a unit coefficient and j≥2, and the elementary quadratic character change in G(s;p). At 2 the polynomial x²+x+6 has two simple roots mod 2 which lift and differ by a unit; the form is therefore an integral invertible transform of the product of two coordinates, whose Gauss sum is independent of the unit multiplier. Chinese remaindering completes (*).
    
If c_e≠0 and p|r is inert, p necessarily divides e and enters re with exponent two. Every prime with odd exponent in re is split, so ψ(re)=1 and by quadratic reciprocity (re|23)=1. Hence the phase ratio is 1 even at ramified d. In each dual sum set the common marked index n=(r/e)h, where h was the dual summation index. This makes W's argument n/(r²Y_d) and the additive phase exactly the one displayed. Multiplying the coefficients to a common prefactor gives B_r by expanding its product. This proves the identity.

## Exact leading marked variance for fixed r

Let S_p=Σ_(j≥0) |a(p^j)|² p^(−j). For fixed squarefree r as above and any fixed δ>0, uniformly over coprime moduli X^(1/2+δ)≤Q≤X^(1−δ),

    Σ_(c mod Q) | Σ_(n≡c mod Q,r|n) a(n)w(n/X) |²
       = (κ+o(1)) X ∫|w|² ∏_(p|r)(1−1/S_p),

where κ is the original signed square-mean constant. Indeed apply the same additive Parseval and short-shell unit orthogonality proof as for the unmarked case, now with dual scale r²Y_d. At fixed r this is still <<d throughout the needed unwrapped shells. The square-mean constant of B_r is κ times the product of the local factor ratios at p|r. For clarity, removing the finitely many original prime factors from the mean uses convolution with the inverse local power series S_p(t); the coefficients of that inverse have polynomial growth, so summing them at t=1/p converges absolutely. This follows from the split cases a(p)=2 or −1 and the inert case a(p)=0 (or directly from the degree-two recurrence and its unit-modulus roots). Reinstating the new factors is justified in the same way since B_r(p^j) grows at most linearly in j for fixed p. The dual prefactor and shell length divide the constant by r².

The local algebra is exact. Write λ=a(p), ψ=ψ(p), t=1/p, a_j=a(p^j), a_(−1)=0, S=Σ a_j²t^j, and T=Σ a_j a_(j+1)t^j. The recurrence gives T=λS/(1+ψt) and S−1=λ²t S+t²S−2λψt²T. Thus

    p^(−2) Σ_(j≥0)(p λ a_(j−1)−ψ a_j)² t^j = S−1.

This accounts for the displayed factors after dividing by S. The marked variance is exactly the original total mass times the physical local mass of p-adic valuation at least one at every marked prime. For inert p this factor is p^(−2), not p^(−1).

Finally the exact common shell admits the same Kloosterman shift step as in [the preceding Gram checkpoint](kaczynski_grh_s3_all_moduli_shifted_gram_decorrelation_20261211.md). The uniform absolute shifted bound for fixed r is O_(r,ε)(Q^(3/2+ε)√gcd(h,Q)); its proof expands the single shell as before. In particular for one fixed r we have genuinely controlled residue translations in the same range, not merely a restricted diagonal. Open: coherent cross-row estimates when r grows and is summed with signed coefficients. Distinct r lead to different dual scales and inverse phases even though each individual row is now exact; treating all such rows as independent would not address the prime problem.
