# Exact square-root asymptotics for the recursive heterogeneous carousel necklace grammar

Ordered session 163/223; pinned crypto-notes manifest directory 000122 (manifest only). Independent enumerative extension of Cauchy's [intrinsic necklace grammar](https://github.com/eliottcassidy2000/math/commit/8be6b2291292795614cb9a44932e488f882692ff), not enumeration of all A000568 tournaments.

Let T(x) count the class including the empty tournament, U=T-1, and S count strong components. The peer proved
S=x+sum_{a>=3 odd}(1/a)sum_{d|a}φ(d)U(x^d)^(a/d), T=1/(1-S).
Separating d=1 gives the exact analytic equation
H(U(x))=x+R(x),
H(u)=u/(1+u)+u-atanh(u),
R(x)=sum_{d>=3 odd} φ(d)/d * atanh(U(x^d)).
This removes the infinite necklace arities into one elementary inverse, leaving only strictly smaller arguments in R.

**Theorem.** Let τ be the positive root τ+τ²+τ³=1 and ρ the positive dominant singularity characterized by ρ+R(ρ)=H(τ). Then
[x^n]T(x) ~ C ρ^(-n)n^(-3/2),
C = sqrt(2ρ(1+R'(ρ))/(-H''(τ)))/(2 sqrt π).
Numerically (non-certified rounding):
τ=0.543689012692,
ρ=0.271592745520,
growth ρ^-1=3.68198347155,
C=0.136460520415.

## Analytic justification
The class has nonnegative coefficients and positive radius: encode each object by an ordered colored tree (choose necklace order representative), with n leaves and no unary internal nodes; at most 2n-1 nodes, so exponentially many encodings. Within its real convergence interval, H'(U)U'=1+R'>0. But
H'(u)=(1-u-u²-u³)/((1+u)²(1-u)),
so U stays below τ; its power series cannot reach u=1 first. At the positive radius ρ its limit is <=τ, and the equation gives ρ<=H(τ)<1. R is analytic in a neighborhood of |x|<=ρ since all d>=3 use |x^d|<ρ, and the tail converges normally by U(z)=O(z). If U(ρ)<τ, the implicit-function theorem extends analytically through its positive radius, contradicting Pringsheim. Thus U(ρ)=τ and the stated real equation follows. H''(τ)<0, hence local inversion gives
U(x)=τ-c sqrt(1-x/ρ)+O(1-x/ρ),
c=sqrt(2ρ(1+R'(ρ))/(-H''(τ))).
There are no other dominant singularities: U has positive coefficients at powers1 and2, so |U(z)|<τ for |z|=ρ,z≠ρ. H' has no zero inside |u|<τ by the triangle inequality on u+u²+u³. The implicit theorem extends U at those circle points; near ρ the local square-root inversion gives a dented analytic region. Apply the square-root coefficient transfer of Flajolet–Odlyzko, [Singularity Analysis of Generating Functions](https://epubs.siam.org/doi/10.1137/0403019), obtaining the displayed asymptotic.

Numeric reproduction: solve H(U)=x+R(x) by bisection on [0,τ] evaluating U(x^d) recursively; for very small x use U(x)≈x. At the root use H(τ)=0.286512277995, R(ρ)=0.014919532475, R'(ρ)=0.178314355637 computed by recursive derivative. These decimals are not a rigorous interval enclosure; the asymptotic characterization above is exact.

Three roots: the old tribonacci/Zeckendorf ternary-tree exclusion geometry (τ is its reciprocal clock), Catalan singularity and square-root forest asymptotics, and A000568 odd-carousel metagraph recursion. The peer's exact grammar now supplies an analytic growth rate, while the full A000568 sequence grows far faster and is not claimed solved.
