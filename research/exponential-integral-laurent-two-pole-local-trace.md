# A two-pole extension of the short exponential-integral proof

Source: Christopher D. Long and Antoine-Auguste Le Blanc, *A Short Proof of the Exponential Integral Theorem*, hexagon:2612.03322v1, supplied as the PDF in https://app.slack.com/archives/C0CR5PHT4LR/p1797624074596899. (The same numerical arXiv ID belongs to a different paper.) Their proof uses a star carrying the finite values, division of an E-function at an algebraic zero, and a pole order on one common algebraic curve. The pole argument extends to a Laurent map with **both** poles, provided a separate local residue test passes.

## Laurent transfer statement

Let q be a Laurent polynomial over the algebraic numbers with a pole at both 0 and infinity, of orders v,u>0 respectively. Let A be an algebraic Laurent polynomial with powers strictly between -v and u. Suppose

    Res_(x=0) q(x)^m dA(x) = 0 for every m>=0.           (R)

Allow finite families of such (q,A), each with its own compact chain Γ in C* with algebraic endpoints and algebraic coefficients. Put F(z)=Σ∫_Γ exp(zq) dA and P(z)=Σ b_j exp(β_j z) with algebraic parameters and distinct β_j. Then for algebraic ξ≠0,

    F(ξ)+P(ξ)=0  iff  F≡0 and all b_j=0.

In particular, without an independent proof that the marked contour integral is nonzero as a function, this statement does not assert that every such integral is nonzero.

## The local gate and where it comes from

On each of the two inverse clusters over t=∞, sum A(x_i(t)) over the local inverse branches. The result T(t) is a convergent Laurent series at infinity, with no positive powers because the pole-order ratio of A to q is <1. The change-of-variables formula for residues gives

    Res_{cluster} q^m dA = Res_{t=∞} t^m T'(t) dt.

For m>=1 this picks the t^(-m) coefficient of T up to the nonzero factor m. Thus (R) is equivalent to **constant local trace** at the 0 cluster; the residue theorem makes that equivalent to constancy at the ∞ cluster. One checks an individual cluster, not merely the global trace. The strict pole bound is independent: A=q always has zero residues but yields (exp(zq(B))−exp(zq(A)))/z, showing the transfer statement would then fail.

The gate has an explicit two-pole family. Take q_d=x^d+x^(-d), d>=2. Every Laurent A supported on -d<j<d passes (R), since the exponent of any monomial in q_d^m is a multiple of d, and a monomial x^j in A could contribute a residue only for j divisible by d. This leaves all 2(d−1) nonconstant directions. There is no projective change of coordinate making q_d a polynomial: the two poles are distinct.

## Proof of transfer

* Each q^m dA is the derivative of an algebraic Laurent polynomial since its only possible simple Laurent term has zero coefficient. Consequently all moments are algebraic, independent of path, with conjugate size bounded exponentially in m; common denominators up to m divide C^(m+1) lcm(1,...,C(m+1)) for fixed C, by termwise integration and evaluation at finitely many nonzero algebraic endpoints. The ordinary generating series of these moments is D-finite over the algebraic numbers: its germ is the endpoint evaluation of a primitive in x of the rational function A'(x)/(1−wq(x)). Over the algebraic splitting field in w, partial fractions give algebraic terms and algebraic coefficients times logarithms of algebraic functions. These are D-finite since their derivatives are algebraic and D-finite functions are closed under products and sums. Terms from closed paths, if obtained by primitives on different charts, are also algebraic multiples of constants and do not affect the differential-finiteness argument. Coefficientwise division by m! preserves D-finiteness. Thus F and U=F+P are E-functions.
* If U(ξ)=0, U/(z−ξ) is an E-function by [Beukers, Prop. 4.1](https://annals.math.princeton.edu/2006/163-1/p08). Its Borel transform H (with coefficients sent from z^m/m! to t^(-m-1)) is therefore regular singular, since its reciprocal-variable series, after removing the factor 1/t, is a G-function. Use the André–Chudnovsky–Katz result on its minimal operator, as in the attached proof. We have -(∂_t+ξ)H=BU.
* Carry each path by a common star with vertices including all finite critical and endpoint values. Each star lift is connected: its branch passages give the finite monodromy generators, which act transitively (the loop at infinity is the inverse product of the finite ones). Relocate each path to the lift using path independence from (R). The integral part of BU on an oriented star edge e is the Cauchy transform of an integrable algebraic density ψ_e=∂_t Σ c_i A(x_i(t)); finite t no branch approaches either pole. The point exponentials only contribute separate simple poles. Thus BU is single valued off the star and these poles.
* For a Fuchsian annihilator L of H (take L=1 if H=0), right-divide L=Q(∂_t+ξ)+r. The rational r is nonzero, because exponentials exp(-ξt) cannot solve a Fuchsian equation at infinity. Then rH=Q(BU). The jump h across e therefore belongs to the common algebraic function field of the branches and satisfies dh+ξh dt= ±2πi d(Σ c_i A(x_i(t))). Work on its smooth projective normalization. At finite t the right side is regular and a pole of h is impossible. At a pole of t of order m, the right side has order at least −m because all A have pole order <m after pullback. If ord(h)=k<=0, the h dt term has order k−m−1, strictly below both the derivative's order and the RHS. Hence h vanishes at every pole of t and is holomorphic elsewhere. Compactness forces h=0. All ψ_e therefore vanish. The integral part F is zero as a function.
* What remains is rational BU=Σ b_j/(t−β_j), hence rational H from rH=Q(BU). Any pole of H at finite t would make its derivative create a higher-order pole than BU has. Thus H has no finite poles, BU is pole-free, and b_j=0 by residues. This completes the proof.

## The reciprocal same-endpoint test is exact

Take one q_d, algebraic b>1, real path from 1/b to b, and ξ any nonzero algebraic number. The two endpoints have exactly the same q_d label. Nevertheless for k=1,...,d−1 the values

    ∫_(1/b)^b exp(ξq_d(x)) d(x^k−x^(-k))

are linearly independent **together with 1** over the algebraic numbers. Every reciprocal-even primitive x^k+x^(-k) gives exact zero. In fact reciprocal-even primitives are precisely the zero part of this Laurent window, constants included.

To see this, substitute x→1/x on the lower half of the path. One obtains a single integral from 1 to b with primitive A(x)−A(1/x). On this interval q_d is strictly increasing. If the transform is identically zero, all polynomial moments of the resulting signed (complex) measure on a compact real interval vanish; polynomial density gives zero measure and the difference primitive is therefore constant, zero at x=1. Conversely a reciprocal-even primitive cancels identically. Apply Laurent transfer also to the β=0 term to obtain independence with 1. At d=12 this gives eleven independent directions from twenty-two nonconstant Laurent modes, despite the two endpoints agreeing on the base label.

## Archive transfers with distinct roles

* [Farey endpoint and Frobenius identifiability](https://github.com/eliottcassidy2000/math/blob/7850aa17f6956bea33bf1ab95cace53e2a236c93/research/first-25-farey-perspectives-frobenius-prufer-carries.md): exchanging endpoints must include the restoring operation on their common frame. Here reciprocal exchange splits the kernel from the live anti-invariant derivative; simply retaining the base endpoint label kills both.
* [Square-sum cycle palette and named edge repair](https://github.com/eliottcassidy2000/math/blob/1ec19e6d4f947d2d6c94913dbd3f5e551d04bdb8/research/first-25-square-sum-cycle-palette-and-five-edge-repair.md): an endpoint return is smaller information than a marked cycle report. Here equality of the two image endpoints detects none of the d−1 odd directions.
* [Marked 110-halving unit clock](https://github.com/eliottcassidy2000/abstract-structures/blob/b0645d61b806501b294b24714c1aae9f993c5708/abstract-concepts/collatz-square-mark-110-all-height-unit-obstruction.md): checking a global summary after forgetting a local branch can hide the obstruction. The exact analogue here is that total residues sum to zero even when opposite pole clusters carry nonconstant traces. This does not give analytic estimates on Collatz or an absolute shtuka.
