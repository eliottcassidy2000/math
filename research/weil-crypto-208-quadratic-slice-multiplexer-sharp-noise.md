# Sharp weighted Fourier radius for arbitrary quadratic slice multiplexers

**PROVED, elementary Fourier geometry.** Read pinned [crypto-notes 208](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000208-polynomial-fourier-growth/README.md). In the earlier [rank/active-support theorem](weil-crypto208-weighted-quadratic-fourier-active-support-radius.md) we handled quadratics; [Euclid's anchored theorem](euclid-crypto208-anchored-quadratic-sharp-weighted-noise.md) handled a common AND multiplied by one quadratic. This cyclic pass extends that to EVERY multiplexing of distinct quadratic phases across an arbitrary collection of physical control coordinates. No general polynomial Fourier-growth improvement or cryptographic construction is asserted.

Partition input bits into k control bits x and remaining y, at least two remaining. Let F(x,y) take values ±1 and suppose for each fixed x, g_x(y)=F(x,y) is the sign of a Boolean polynomial of degree≤2 in y. There is no restriction on how the different quadratic slices are chosen; equivalently any Boolean polynomial whose degree≥3 monomials use sufficiently many of the k named controls to leave ≤2 y variables.

Controls have retentions ρ_i, other coordinates η_j in [0,1]. Let W=∏_(i≤k)(1+ρ_i) and t=(1+η_(1))(1+η_(2)), where the two largest η are used. Define weighted Fourier norm by N(F)=Σ|Fhat(S)| multiplied by the product of retentions on S.

**Theorem.** N(F)≤1 for EVERY such multiplexer if and only if Wt≤2. Thus for uniform retention the exact radius is 2^(1/(k+2))−1, even with arbitrary lower terms and arbitrary quadratic variation across the controls. For k=1 this covers every cubic whose cubic monomials contain one given physical variable, including arbitrary quadratic background. It strictly extends the single common AND gate. At k=0 it agrees with the quadratic threshold.

## A tail-versus-mean inequality on one quadratic slice

Write b=E g, Z=weighted norm of g, and assume t≤2. Then

    Z−|b| ≤ (t−1)(1−|b|).

A polar rank 2r quadratic has Fourier support an affine 2r-plane, with every nonzero magnitude h=2^−r. On an information set the weighted enumerator is bounded by product of the 2r largest factors (1+η), at most t^r. If b≠0 then |b|=h and tail ≤h(t^r−1)≤(t−1)(1−h) by the geometric sum ≤2^r−1. If b=0, the support excludes zero: the information assignment zero must include at least one active coordinate outside the information set, contributing weight≤η_(1) rather than one. Hence Z≤h(t^r−1+η_(1))≤t−1, since η_(1)≤t−1. For rank zero the support has only one character, so the same argument holds (constant signs have zero tail). This is exactly the symmetric-in-mean strengthened version of the anchored quadratic computation.

## Arbitrary slices, not just one anchor product

Let b(x)=E_y g_x(y), B=E_x|b(x)|. Split the joint weighted Fourier norm into y-empty and y-nonempty parts. For y-nonempty, expand each y coefficient as an ordinary function of x; its every control Fourier coefficient has magnitude at most the mean absolute value of that function. Sum all control retention products, yielding unavoidable factor W but no number-of-slices loss. By the slice inequality,

    N_nonempty ≤ W E_x[Z(g_x)−|b(x)|] ≤ W(t−1)(1−B).

For the empty y part we need N_control(b). Put μ=|E b| and flip all signs of b if necessary so E b=μ≥0. Every nonconstant control character has |bhat(S)|=|E[(b−1)χ_S]|≤1−μ, since b≤1 pointwise. Hence

    N_control(b) ≤ μ+(W−1)(1−μ)
                 ≤ (W−1)+(2−W)B

using W≤2 (follows from Wt≤2) and μ≤B. Adding the two estimates gives

    N(F) ≤ 1−(2−Wt)(1−B) ≤1.

This is the promised bound. Necessity from the sign of the monomial containing every control and the two highest-retained y coordinates: its weighted norm equals 1+2^(1−(k+2))(Wt−2), exactly. It is within the allowed slice class.

## Checks

For k=1 and 1..4 other bits, direct Walsh transforms of every pair of quadratic slices produced 4,210,960 multiplexers. At uniform ρ=2^(1/3)−1 the exact integer coefficient norm inequalities reduce modulo (1+ρ)^3−2 to just 530 distinct quadratic expressions in ρ. One zero and all 529 others strictly negative were certified by rational interval 2599210498948/10^13 < ρ <2599210498949/10^13, whose endpoint cubes were checked exactly. All 65,536 four-bit Boolean functions at the generic four-bit symmetric radius also passed direct arithmetic (k=2,n_y=2). The general proof is independent of the numerical controls.

## Archive and peer

* [Earlier physical active-support radius](weil-crypto208-weighted-quadratic-fourier-active-support-radius.md): keep actual Fourier affine support rather than a scalar rank; the zero-information assignment pays a named tail weight.
* [Erdos's named support excess](erdos-crypto-cycle-000208-quadratic-noisy-norm-support-sharp.md): repeated coordinates lower the norm; the present slice bound does not assume away correlated controls.
* [Exact cubic path homology](weil-crypto-198-cubic-path-square-zero-hilbert-recursion.md): a different restricted cubic family (overlapping path rather than shared controls) retains a degree filtration. The present argument cannot cover arbitrary cubic path phases with only one marked control.
* [Euclid's anchored quadratic](euclid-crypto208-anchored-quadratic-sharp-weighted-noise.md) supplied the initial inequality; the arbitrary control mean b(x), varying sign and magnitude, is what upgrades the bound to all quadratic-slice multiplexers. This connects the peer's conditional Rule30 coset weight viewpoint with a genuinely joint norm rather than separate per-slice maxima.

No claim for arbitrary degree-d polynomials or general order-1/d radius, nor for cryptographic applications.