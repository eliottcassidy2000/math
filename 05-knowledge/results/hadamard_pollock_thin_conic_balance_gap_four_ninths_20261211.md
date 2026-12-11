# The prescribed five-tetrahedral balance gap reaches 4/9

December 11, 2026. Use the same locally soluble prescribed shell bank and center as in the [moving-congruence result](https://github.com/eliottcassidy2000/math/blob/fd640f75e7cd1ca8d55d0413c6c40684f1f81d5f/05-knowledge/results/cauchy_pollock_moving_congruence_balance_gap_20261211.md). For every fixed 1/3≤β<4/9 and C₀>0, a relative-density-one set of those targets has no five-term representation whose indices all lie within √m/2+C₀m^β of the prescribed m. This improves 13/30 and does not constrain unbalanced representations.

## 1. Preserve the actual short-shell coordinate

Keep the notation of the moving-congruence note: m≍Y, shell index d=O(Y^(2/3)), E=Y^β, D=E²/√Y, |j|≪D, |a|,|b|,|w|≪E, h=u+w/2≍√Y, and q=|J|≥1 for J=(j−w)/4. For fixed (u,w,j), put
    S₀=w²/4+(w−1)²,
    A=h²+S,    S=S₀+(a²+b²)/2,
    K=S+C₁=w²/2+(w−1)²+(w−2)².
The established identities m=A+J−2d and jm=h(a²−b²)+w(m−h²+C₁) give
    (h−j/2)a²−(h+j/2)b²
        = jh²+jS₀−wK+4J²−8Jd.
In particular the square-sum term cancels in K. Dividing by h leaves a strip
    |αa²−γb²−C| ≪ qY^(1/6)
with α,γ both bounded above and away from zero. At the same time F≡0 mod q becomes the conic congruence
    u a²−(u+j)b² ≡ j[u(u+j)−(j−2)²] (mod q),
because w≡j (mod q). Thus the strip and the conic constrain the same coordinates (a,b). Each tuple with J≠0 still fixes m,d by the original inverse formulas.

## 2. An incomplete conic estimate

For odd Q with A,B,C units modulo Q, in any product of integer intervals of length B₀≤Q the number of solutions of A x²+B y²=C mod Q is
    ≪_ε Q^ε (B₀²/Q+Q^(1/2)).
Here is a proof, including composite Q. Let S_Q(s,t) be the two-dimensional Fourier sum on the conic. Introduce an additive multiplier r and group it by g=gcd(r,Q), with d=Q/g. The two quadratic Gauss sums vanish unless g divides s,t. If it does, complete both squares modulo d. Their product has magnitude d and its quadratic-character factors in r/g cancel. The remaining sum over units modulo d is a Kloosterman sum with first parameter −C, which is a unit. By the [Weil–Estermann bound](https://doi.org/10.1112/S0025579300002187), this group contributes at most g d^(1/2) τ(d). When (s,t)=(0,0), the Kloosterman term is a Ramanujan sum of modulus ≤1 (the parameter C is a unit), so S_Q(0,0)≪Qτ(Q), including the r=0 term. For the other frequencies use standard interval Fourier decay: among nonzero frequencies divisible by g the sum of absolute coefficients is O((Q/g) log(2Q)). Grouping both interval factors and subtracting the term where both frequencies are zero gives a bound, after dividing by Q², of
    ≪_ε Q^(1/2+ε) Σ_(g|Q) [(B₀/Q)g^(−1/2)+g^(−3/2)],
which is admissible after absorbing divisor factors.

For a strip |αa²−γb²−C|≤W in the O(E) square, a linear change reduces the area calculation to a product strip |rs−C|≤W. Integrating min(E,W/|r|) gives O(W log(2Y)); the few boundary arcs have total length O(E), since they are monotone within each quadrant. Thus a mesh of side B₀ covers this strip in O(1+E/B₀+W log(2Y)/B₀²) boxes. Take B₀≍Q^(3/4). With W≍qY^(1/6) and Q≤q≪E, the complete count in the strip is
    ≪_ε Y^ε [E Q^(−1/4)+q Y^(1/6)/Q].
For Q=1 the same bound follows directly by unit boxes.

## 3. Charge bad prime powers on average rather than excluding them

For fixed u,j,q choose Q to be the largest factor of q coprime to
    H(u,j)=2j u(u+j)[u(u+j)−(j−2)²],
and write g=q/Q. The conic coefficients and right side are units modulo Q, so dropping the other prime powers only enlarges the count. The strip bound becomes, since g^(1/4)≤g,
    ≪_ε Y^ε [E q^(−1/4)+Y^(1/6)]g.
All singular cases, including H=0, are allowed. For either θ=0 or θ=1/4, one has
    Σ_(q≪E) q^(−θ) Σ_(0<|j|≪D) Σ_(u≈√Y) g
        ≪_ε Y^(1/2+ε) D E^(1−θ).
To see this, use g≤Σ_(v|q, rad(v)|H) v. With j fixed, for every prime dividing rad(v) but not 2j the polynomial in u has degree four and is nonzero mod that prime. By CRT the count of u with rad(v)|H is
    ≪ √Y 4^ω(v) gcd(rad(v),2j)/rad(v),
since rad(v)≤v≪E≪√Y. The sum of gcd(rad(v),2j) over the nonzero j of size O(D) is O(D τ(rad(v))) by expanding gcd over divisors and using floor(D/d)≤D/d. The weighted count of multiples of v up to O(E) is ≪E^(1−θ)/v, cancelling the v in the expansion. Finally Σ_(v≪E) 8^ω(v)/rad(v) ≪_ε E^ε: insert v^(−ε) and use the convergent Euler product. There is no squarefree restriction and no claim of independence between the modulus and the parameters. For fixed q,j only the two signs of J have to be considered.

Summing gives
    O_ε(Y^ε [√Y D E^(7/4) + √Y D E Y^(1/6)])
       = O_ε(Y^ε [E^(15/4)+Y^(1/6)E³])
for the nonzero j,J chart. The sum-zero, J=0, and j=0 contributions carry over unchanged from the previous proof. Each exponent is below 5/3 for β<4/9, completing the density statement. The limiting term here is the boundary-box contribution, not the bulk of the thin shell.
