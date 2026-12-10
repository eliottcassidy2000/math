# Short Pollock centers also cover odd squarefree moduli

For every ε>0 there is a finite palette of positive tetrahedral values and a constant C_ε with the following property. For every odd squarefree modulus M, choose one common center a, independent of the target, with a≤C_ε M^(3/4+ε). Every residue mod M is represented by **four positive tetrahedra in two pairs of center a**, plus one positive tetrahedron from that palette. For prime moduli the fifth term can be omitted by the [prime box argument](pollock_short_fixed_centers_mod_prime_20261210.md), independently obtained in the [Slack prime-box derivation](https://app.slack.com/archives/C0CR5PHT4LR/p1796905875165789). The new issue is controlling composite-modulus frequencies and nonunit targets simultaneously.

This result concerns modular coverage, not Pollock's pointwise question. The integer values of the witnesses may be much larger than their residues.

## Unit circle targets over a composite modulus

First let s be a unit modulo an odd squarefree m. In this section C_s(A,B) is the additive Fourier sum of the solutions u²+v²=s mod m. By CRT and the prime Gauss/Kloosterman formula in the prime note,

    C_s(0,0)=∏_(p|m)(p−χ_p(−1)),
    |C_s(A,B)| ≤ 2^ω(m) √m √gcd(A,B,m).

The second bound remains valid if some local frequency pairs are zero, using p+1 rather than 2√p exactly at those primes. CRT changes frequencies by units at each prime, which does not alter which pairs are zero. Thus it is incorrect simply to transfer the uniform p^{1/2} bound to every nonzero frequency modulo m.

Use the triangular weight W from the prime argument at length L, assuming L<m/2. Its Fourier transform is nonnegative, has \hat W(0)=L, and at nonzero A has the elementary bound

    \hat W(A) ≪ min(L,m²/(L·|A|²)),

where |A| is the least absolute representative. This follows by taking the squared geometric sum for the interval and dividing by L. For d|m let U_d be the sum of \hat W(A) over nonzero multiples of d modulo m. Summing the last bound over those representatives gives

    U_d ≪ min(m/d,m²/(Ld²)).

For the first bound, split at |A|=m/L or, when this cutoff is below d, use the second bound. For the second bound sum the inverse-square estimate throughout. Crucially the zero frequency is **not** included in U_d. For frequency pairs other than (0,0) on this sublattice the total weight is U_d²+2LU_d. If d≤m/L this is O(m²/d²), since L≤m/d. If d>m/L the stronger estimate for U_d gives U_d=O(L) and again the total is O(m²/d²). Consequently

    Σ_((A,B)≠(0,0)) \hat W(A)\hat W(B) √gcd(A,B,m)
      ≤ Σ_(d|m) √d · (U_d²+2LU_d) ≪ m² Σ_(d≥1) d^(-3/2).

Fourier inversion thus gives for the weighted circle count

    (L²/m²)∏_(p|m)(p−χ_p(−1)) + O(2^ω(m)√m).

The elementary subpower bounds give 2^ω(m)≪_δ m^δ and ∏_(p|m)(1−1/p)≫_δ m^(-δ). (For either bound the finitely many small primes are absorbed into the constant and each remaining prime contributes at most p^δ or at least p^(-δ), respectively.) Choose L≍_δ m^(3/4+δ), with δ>0 small; to compare the displayed powers use a smaller subpower exponent, say δ/2, in those two estimates. This makes the main term larger than the error for sufficiently large m. For the remaining finite m use any lift of the nonempty local circles, via CRT, and enlarge the bound constant. Thus every *unit* circle target has radii |u|,|v|≪_δ m^(3/4+δ). The case m=1 is immediate.

## A fixed fifth-slot palette pays for nonunit targets

Choose k distinct positive tetrahedral values c₁,...,c_k, independent of M. Set B=∏_(i<j)|c_i−c_j|, a fixed nonzero integer. For every Z, the product ∏_i gcd(M,Z−c_i) is at most M times a constant depending only on the palette: at any p∤B, at most one difference is zero mod p, while primes dividing B have bounded total overcount (M is squarefree). One can use the constant rad(B)^(k−1). Thus at least one singleton c has

    d=gcd(M,Z−c) ≪_k M^(1/k).

Take the center a to be a sufficiently large power of two, so it is a unit modulo M, chosen before the target. For a desired total N use Z=N−4T(a), where T(a)=(a³−a)/6 is the centered tetrahedral value. Select c as above and put m=M/d. Require u=d u', v=d v'. The residual target (Z−c)/(a d²) modulo m is a unit, because gcd(m,d)=1 and all prime divisors of M in Z−c are in d. Solve its unit circle using the first part. Modulo d both sides of the original radius equation already vanish. The resulting absolute radii satisfy

    |u|,|v| ≪_δ d (M/d)^(3/4+δ)
             ≪_(δ,k) M^(3/4+δ+(1/4−δ)/k)

when δ<1/4. Choose δ small and k large in terms of ε so the exponent is at most 3/4+ε. The center a can be chosen as the smallest power of two exceeding the uniform radius bound by at least two; doubling costs only a constant. All a±u,a±v are then at least two in the centered convention; replace radii by their absolute values if desired. The identity 4T(a)+a(u²+v²)+c proves the required coverage.

The finite palette is used only to keep a product of simultaneous bad prime divisors under control, not to force a particular target to be a unit at every prime. It therefore does not conflict with the [prime-target palette obstruction](pollock_prime_palette_uniform_sieve_20261210.md), which concerns fixed ratios of the *whole* center tuple in exact integer representations.
