# The coherent Möbius-box loss is exactly a multiplicative ray energy

December 10, 2026. The [whole Möbius rectangle](dirichlet_grh_mobius_rectangle_exact_coherent_collision_loss_20261210.md) exhibits an X² log X loss after exact product collisions. The [short-rectangle diagonal](dirichlet_grh_irrational_bilinear_rectangle_exact_diagonal_20261210.md) alone cannot explain which weights survive reassembly. Here the leading coherent term is an explicit positive quadratic form, and a symmetric, genuinely signed weight can eliminate it. This is a long-time estimate for the Möbius factorization family, not cancellation in the original prime/Vaughan remainder.

Let χ be any Dirichlet character modulo q, put X≥2, and use a smooth complex weight w supported in [1,2]². Define
    P_w(t)=Σ_(m,n≥1; gcd(m,n)=1) μ(m)μ(n)χ(mn) w(m/X,n/X)(mn)^(−it).
Use the nonnegative probability time kernel K_T with Fourier transform (1−T|ξ|)_+ as in the whole-box note. For T≥4X² and arbitrary center t₀,
    ∫ |P_w(t)|² K_T(t−t₀) dt
      = δ_q X² log X · ∫_0^∞ |R_w(u)|² du
        + O_(w,τ)( X² [1+log C_τ(q)] ),
where 0<τ<1/2 is arbitrary and
    R_w(u)=∫_0^∞ w(x,u/x) dx/x,
    δ_q=∏_(p|q)(1−1/p)^4 ∏_(p∤q)(1−1/p)^4(1+4/p),
    C_τ(q)=∏_(p|q)(1+p^(−1+τ))^4 .
The estimate is uniform in the character, the center and T in the stated range. For q≤X^A, log C_τ(q)=O_(τ,A)((log X)^τ) and δ_q≫(1+log log(3q))^(−4). Thus the leading term is an asymptotic uniformly across polynomial conductors when R_w is nonzero. For fixed q, ray-null weights R_w≡0 have energy O_q,w(X²), with the logarithmic loss completely removed.

## Exact product grouping and a summable progression estimate

Distinct products ≤4X² have log separation at least 1/(4X²), so the time kernel kills their cross terms exactly. On any remaining squarefree product all Möbius phases agree, and |χ|² demands coprimality with q. Each exact coincidence of two ordered coprime squarefree products is uniquely
    m=da, m′=db, n=bc, n′=ac, gcd(a,b)=1.
Here a,b,c,d are pairwise coprime and squarefree, and all are units modulo q. Conversely every such quadruple gives a counted coincidence. The weight is w(da/X,bc/X) conjugate(w(db/X,ac/X)).

Split into dyadic bands L≤max(a,b)<2L. On support, a,b are comparable to L and c,d comparable to X/L, with absolute comparability constants. On each band the four-variable function after these scalings is bounded, compactly supported and has bounded one-dimensional slice variation uniformly in all other coordinates. This remains true with the band's sharp boundary. For prescribed divisibilities d_i|n_i on the four coordinates, summing this function over the associated progression grid gives its volume times X²/(∏d_i), with error bounded by
    O_w( X²/(∏d_i) · min(1,Σ_i d_i/L_i) ),
where the L_i are L or X/L. To see the first-order estimate when the mesh is small, telescope the four one-dimensional Riemann sums using bounded variation. For larger meshes use the trivial normalized count: each coordinate is in an interval of length O(L_i), and if d_i exceeds the upper endpoint there are no positive multiples at all. Otherwise the additional +1 is bounded by a constant times L_i/d_i. This supplies the capped estimate uniformly.

The squarefree/pairwise-coprime condition has a multiplicative divisibility expansion with local factors
    ∏_(i=1)^4 (1−1_(p|n_i))
      + Σ_i (1_(p|n_i)−1_(p²|n_i))∏_(j≠i)(1−1_(p|n_j))
at p not dividing q; at p dividing q keep just the all-units product. In the first factor every degree-one divisibility term cancels. Thus all nonconstant local terms have total p-exponent at least two, with bounded coefficients. Write h(d_1,…,d_4) for the resulting expansion. Its absolute norm with denominators (∏d_i)^(1−τ) is O_τ(C_τ(q)), since the nontrivial local corrections away from q are O(p^(−2+2τ)). The volume coefficient (the absolutely convergent local mean) is precisely δ_q.

Since min(1,Σ d_i/L_i)≤(Σ d_i/L_i)^τ, or by applying the bound coordinate by coordinate, the error on one band is O_w,τ(X² C_τ(q)·min(L,X/L)^(−τ)). Independently the error is O_w(X²) by the bare quadruple count and bounded volume. Over all dyadic L up to 2X the sum of the better of these two errors is O_w,τ(X²[1+log C_τ(q)]): only O_τ(1+log C_τ(q)) bands can have their smaller length below C_τ(q)^(1/τ), and further errors are geometric. This summable progression error is what allows complete cancellation at fixed conductor, not just o(X² log X).

## Compute the continuum collision form

For the orientation a≤b put u=a/b, x=db/X, y=cb/X. The scaled band volume is
    (log 2) ∫_0^1∫∫ w(ux,y) conjugate(w(x,uy)) dx dy du.
Indeed the scale variable b/L contributes d(b/L)/(b/L) on [1,2], after changing the c,d coordinates. The reverse orientation contributes its complex conjugate; the diagonal has zero continuous volume. With s=uxy and z=ux the two orientations combine to
    2 Re ∫ ds ∫ dx/x conjugate(w(x,s/x)) ∫_(0<z<x) w(z,s/z) dz/z
    = ∫ |R_w(s)|² ds.
Thus one band has continuum volume (log 2) times this ray energy, and there are log X/log 2+O(1) bands (outside the natural integer-product range the contribution is zero). This gives the formula. The bounds on q follow by splitting its prime divisors at log(3q) and using the ordinary prime product estimate; for log C_τ bound the smaller primes by the sum over all integers and the number of larger prime divisors by log q/log log(3q). These bounds do not require any prime distribution in character classes.

For the unweighted square the same bounded slice variation proof gives ray energy 2(3−4 log 2): equivalently integrate 2(2−1/u)² over 1/2≤u≤1. More generally the leading cross energy for two weights is the inner product of their ray profiles, by polarization. An example of a nonzero symmetric ray-null weight is
    w=(x∂_x−y∂_y) Ψ,  Ψ(x,y)=(x−y) h(x)h(y),
with a nonzero smooth h supported in (1,2). The differential is the derivative in log x along xy=s, so its ray integral is exactly zero. Unlike antisymmetrizing a summand, this weight is symmetric and does not trivially cancel each ordered pair. The obstruction and its repair are both in the actual Möbius box at long time. Applying the repair without changing the fixed-character prime identity, or proving the remaining signed pointwise estimate, is still open.


## The minimum symmetric separable signed repair has rank three

The ray constraint can be tested by a one-dimensional Mellin transform. Write \(F_i(s)=\int_0^\infty f_i(x)x^s\,dx\) for compactly supported factor rows. For a separable symmetric weight \(w=\sum_i \epsilon_i f_i\otimes f_i\), the Mellin transform of R_w is \(\sum_i \epsilon_i F_i(s)^2\), by changing variables u=xy. The transforms are entire. If the real symmetric rank is one or two, this sum can vanish identically only for the zero weight: in rank two factor the sum of two squares (over the complex numbers) and use the absence of zero divisors among entire functions and injectivity of the Mellin transform. This rules out a nontrivial rank-one or rank-two real symmetric repair. Allowing positive semidefinite weights of any rank does not help, since the sum at real s is then a sum of nonnegative real squares.

Rank three is attained. For a nonzero compactly supported smooth f let D=x∂_x and take
    w=(D²f)⊗f + f⊗(D²f) − 2 Df⊗Df.
This equals (x∂_x−y∂_y)²(f(x)f(y)); its ray integral vanishes by two integrations along log x, and it is symmetric. The three factor rows f,Df,D²f are linearly independent: a dependence would give a nonzero constant-coefficient polynomial times the entire Mellin transform of f identically zero. The displayed coefficient matrix on those three rows is invertible, so its symmetric rank is exactly three. This is the minimum number of separable symmetric directions that cancels the coherent collision energy without using an identically antisymmetric row.

There is also a sharp structural limitation: ray-nulling annihilates every continuum product-only test \(\int w(x,y)F(xy)\,dx\,dy\), since that test pairs F with R_w. Thus it cannot preserve an originally nonzero radial main term of the fixed prime identity by itself. It is a filter for the part of the kernel not fixed by the product observable; the radial term still needs an arithmetic cancellation method.
