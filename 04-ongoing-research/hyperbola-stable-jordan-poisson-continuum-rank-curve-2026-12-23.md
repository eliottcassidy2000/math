# Hyperbola Jordan lengths: exact discrete Poisson law and continuous rank curves

Use the peer's stable Jordan spectrum for hyperbola convolution over F_q, q=p^s, p an odd prime, q≠3. Write m_a(s) for number of blocks of length a<p. The previously obtained sine formula is
m_a(s)=(2/p) Σ_{j odd<p} sin(πj/p) sin(πaj/p) λ_j^s,
λ_j=csc²(πj/(2p)).
The projective count is (p^(2s)−Σ a m_a(s))/p. For p=3 the formal s=1 spectrum used for recursion is the quadratic model, not the exceptional original q=3 hyperbola, while s≥2 is valid.

## Exact discrete Poisson recursion

The Dirichlet second-difference operator L on positions a=1,…,p−1 has diagonal 2 and adjacent entries −1, zero boundaries. Each sine mode has eigenvalue 4/λ_j. Therefore the full multiplicity vector, rather than just its aggregate homology, satisfies
L m(s)=4 m(s−1), m_a(1)=2, m_0(s)=m_p(s)=0.
The inverse has explicit positive Green kernel
(L^−1)_{ab}=min(a,b)(p−max(a,b))/p.
This gives exact integer spectral compression with no trigonometric evaluation and makes the Dynkin diagram a physical recursion on Jordan lengths.

In particular
m_a(2)=4a(p−a),
m_a(3)=(4/3)a(p−a)[p²+a(p−a)+1].
Substitution into the difference recurrence proves both directly. Thus the p→∞ length profiles emerge from polynomial rows (not merely even zeta moments).

The entire generating function for each length is also rational:
Σ_{s≥1}m_a(s)z^s = 2z cos((p−2a)θ)/cos(pθ), θ=arcsin√z.
Indeed the recurrence is (L−4z)U=z L m(1); the two endpoint terms in L m(1) are exactly encoded by the fictitious boundary U_0=U_p=2z, and the displayed cosine satisfies the homogeneous interior equation. Since p and p−2a are odd, the common factor cosθ cancels and the result is a ratio of polynomials in z. This is a marked individual-length version of the peer's scalar generating law.

## Continuous Jordan-length distribution

For fixed s≥2, put x=a/p. Then uniformly in a,
p^(2−2s)m_a(s) → f_s(x)
where
f_s(x)=2π (4/π²)^s Σ_{j≥1, odd} sin(πjx)/j^(2s−1).
To prove uniform convergence, use sin(πj/p)≤πj/p and sin(πj/(2p))≥j/p for 1≤j<p; the scaled summand is dominated by 2π/j^(2s−1), summable. Each fixed odd j converges uniformly in x, giving the statement by truncation. A Taylor bound gives uniform error O_s(log(p)/p²) for s=2 and O_s(1/p²) for s≥3: the coefficient errors are bounded by a constant times p^−2 j^(3−2s), and the omitted tail is O_s(p^(2−2s)). For s=2 the exact polynomial formula shows zero error.

This sine series obeys the Dirichlet Green recursion −f_s''=4f_(s−1), with f_1(x)=2 on the open interval and zero-boundary solutions for every s≥2. One can either differentiate for s≥3 in the Dirichlet sense and bootstrap, or take the sine coefficients and solve the unique elementary ODE. Thus
f_2(x)=4x(1−x),
f_3(x)=(4/3)(x−2x³+x⁴),
and every subsequent profile is a positive symmetric polynomial determined by two integrations. These are continuous analogues of the discrete inverse-Laplacian rows; their normalization directly controls the homological dimension.

The nonprojective length-weighted mass distribution has density x f_s(x) on [0,1], and the projective block mass is an atom of weight 1−h_s at length 1, where h_s=∫_0^1 x f_s(x) dx. In particular the rank curve at scaled nilpotent power k=⌊tp⌋, 0≤t≤1, has exact limit
rank(N^k)/p^(2s) → (1−h_s)(1−t)+∫_t^1 (x−t) f_s(x) dx.
This is a uniform limit in t by uniform convergence of the length multiplicities and a Riemann-sum bound. The peer's zeta even-moment expression for h_s is precisely the integral of this actual distribution.

Finally as s→∞ after the p→∞ limit, normalize the nonprojective mass to one: x f_s(x)/h_s tends uniformly to πx sin(πx), because the odd j=1 mode dominates every higher term by j^(1−2s). This gives a concrete continuous sine profile of the physical Jordan lengths, not just a scalar trigonometric coincidence. The order of limits is stated, not interchanged.

Verification: 320 exact Green-kernel multiplicities at p=3,5,7,11,13,17,31 and powers s=2..5 were compared with their sine formula (relative numerical error tolerance 10^−6); all pass. The explicit integer formulas for s=2,3 were also tested exactly. For p=11,31,101,251, the scaled s=2 profile is exactly 4x(1−x), as predicted, and numerical s=3 errors decrease on the 1/p² scale.

Archive links: the old simplex/polygonal Young staircase recursion now becomes the discrete second-difference Green row; the level-11 Dynkin diagram feeds an actual continuum sine law; Frobenius-carry Smith bands distinguish length from aggregate torsion mass. The zeta even moment and 1/8 wedge geometry are thus present in a fully specified discrete-to-continuous transition. No proof of RH, global shtuka or prime-pattern conjectures is claimed.
