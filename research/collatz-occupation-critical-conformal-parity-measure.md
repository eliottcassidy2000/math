# The occupation-critical conformal parity measure of a putative escaping Collatz orbit

A new measure-level consequence of the literal orbit, not a probability model and not a Collatz proof. The archived [factor-complexity occupation inequality](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/session307_symmetry_and_collatz_20261113/PARITY_COMPLEXITY.md) gives the entropy upper bound on the physical occupation exponent. The [critical moment and curved-ballot crosswalk](https://github.com/eliottcassidy2000/math/commit/3844263126c50542a1b0a797536f76738cc8e80b) gives a universal upper exponent H=H₂(log₃2) and even convergence at H. Neither scalar inequality by itself supplies a symbolic law at the orbit's own abscissa. We construct one even when the critical Dirichlet sum converges.

## 1. Definition and exact statement

Let x_j be a positive nonrepeating shortcut Collatz orbit, with T(x)=x/2 at even x and (3x+1)/2 at odd x. Then x_j→∞, since every bounded interval contains only finitely many positive integers. Let e_j=x_j mod2 and ω_j=(e_j,e_(j+1),...) be its actual one-sided parity tail. Write θ=ln2/ln3, c(0)=1/2, c(1)=3/2. Let d≥0 be the abscissa of convergence of Z(s)=Σ_j x_j^(-s); this equals limsup_(X→∞) log N(X)/log X, N(X)=#{j:x_j≤X}, by dyadic summation and the lower bound Z(s)≥N(X)X^(-s) when s≥0. Thus d≤H by the archived true-orbit bound, and d≤h₂-language, the binary factor entropy, by [Terras's parity bijection](https://matwbn.icm.edu.pl/ksiazki/aa/aa30/aa3034.pdf#page=2). This is not an assertion that d=H or that entropy alone determines d.

**Theorem.** There exists a probability μ on the tail limit set Ω=∩_J closure{ω_j:j≥J} such that for every continuous function f of future parity bits,
    
    ∫ c(e₀)^(-d) f(shift ω) dμ(ω) = ∫ f(ω) dμ(ω).                 (1)

This is a conformal *occupation* measure, not necessarily shift-invariant. In particular the entire cylinder bank satisfies
    
    2^d μ([0u]) + (2/3)^d μ([1u]) = μ([u])                        (2)

for every finite word u (including the empty word). The formula retains the full suffix mark. If d>0, it implies

    μ([1]) = (2^d−1)/(2^d−(2/3)^d),
    E_μ[3^(-d K_l)] = 2^(-dl),                                  (3)

where K_l is the count of ones in the next l bits. It gives an exact multi-clock restriction for every l, not only the one-site weighted odd frequency.

## 2. Slowly varying correction at a convergent critical series

If Z(d)=∞ use g(t)=1. Otherwise construct g(t)=exp(h(t)) on t≥0 with h continuous, nondecreasing and piecewise linear, slopes ε_m=1/m tending to zero. Choose T_1=0 and T_(m+1)>T_m+1 successively, set h(t)=h(T_m)+ε_m(t−T_m) on [T_m,T_(m+1)], and choose the endpoint so that

    Σ_(T_m≤ ln x_j<T_(m+1)) exp(h(ln x_j)−d ln x_j) ≥ 1.

Such a finite endpoint always exists: the tail at exponent d−ε_m diverges by definition of d, and the multiplicative constant exp(h(T_m)−ε_m T_m) is fixed within this block. The number of states in any bounded height interval is finite. This yields Σ_j g(ln x_j)x_j^(-d)=∞. Because h(t)=o(t), the modified series Z_g(s) is finite for s>d. Also g(t+u)/g(t)→1 uniformly for |u| bounded, as follows directly from the tail bound on slopes of h. This elementary Patterson-type construction handles precisely the possibility that Z(d) converges. It does not increase the abscissa. At d=0 the unmodified series already diverges; no correction is needed.

For s>d define

    μ_s = (1/Z_g(s)) Σ_j g(ln x_j)x_j^(-s) δ_(ω_j).

As s decreases to d, Z_g(s) tends to infinity by monotone convergence; every finite initial set of indices gets vanishing mass. By compactness of the one-sided binary space, select a weak limit μ along s↓d. Since every support point of μ_s is an actual tail, and finite initial mass vanishes, μ is supported on Ω.

Set w_j(s)=g(ln x_j)x_j^(-s). The *literal* Collatz ratio obeys

    x_(j+1)/x_j = c(e_j)(1+e_j/(3x_j)),

which tends to c(e_j) uniformly in the two cases as j→∞. The log increment is bounded on the positive orbit, so slow variation gives

    w_(j+1)(s)/w_j(s) = c(e_j)^(-s)(1+o(1)),

uniformly for d<s≤d+1 as j→∞. For continuous f, multiply this relation by w_j(s) f(ω_(j+1)), sum and divide by Z_g(s). The finite initial errors tend to zero; the tail ratio error is uniformly small; and the exact shifted sum differs from ∫ f dμ_s only by the first weight divided by Z_g(s). On taking the weak limit the limit identity is (1). No assumption of stationary parity, independent bits, normalized-carry bounds, or divergence at the critical abscissa was needed.

Iterating (1) gives, for every l and continuous suffix observer,

    ∫ 2^(dl)3^(-d K_l) f(shift^l ω) dμ = ∫ f dμ.                 (4)

Indeed apply (1) first to the function obtained by multiplying f composed with shift^(l−1) by the preceding l−1 weight factors. Taking cylinders gives (2), and setting f=1 in (4) gives (3). The one-site formula follows from normalization. For d=0, (1) is ordinary shift invariance, but no specific one-site marginal follows from that case.

## 3. Consequences of the full measure identity

**Exponential negative-discrepancy bound.** For d>0, every l≥1 and z≥0,

    μ{K_l−θ l≤−z} ≤ 3^(-dz).                                    (5)

This is Markov's inequality applied to the mean-one factor 3^(-d(K_l−θl)) in (4). Since Σ_l (l+1)^(-1−ε)<∞, Borel–Cantelli gives, for every ε>0,

    K_l ≥ θ l − [(1+ε)/(d ln3)] ln(l+1)

for μ-almost every tail, for all sufficiently large l. The same assertion holds simultaneously after every finite shift: (1) with positive bounded c^(-d) makes the pushforward shift_* μ equivalent to μ (indeed boundedly comparable), and countably many null sets remain null. This is a logarithmic curved lower barrier for the *critical occupation limit*, not a pointwise assertion on the original integer orbit's unweighted times.

**Both drift signs remain in every length.** θ is irrational, because 2^b=3^a has no positive integer solution. For d>0 the factor in (4) is never 1 at any fixed positive l. Its expectation is 1, so μ gives positive mass to both K_l<θl and K_l>θl. Since its support is in the tail limit set, both kinds of blocks occur infinitely often in the physical parity itinerary, for every l. A language imposing uniformly strictly positive (or negative) block drift at even one fixed scale on the tail is inconsistent with d>0. A supercritical uniformly expanding hypothetical orbit has d=0, so this does not rule it out.

**Uniform odd density.** If K_l/l converges uniformly on Ω to ρ, then d>0 requires ρ=θ from (4); for ρ≠θ every multiplier lies on the same strict side of one for sufficiently large l. This needs uniformity, not simply the empirical limit along the initial word.

**Entropy and translated cylinders.** The known unmarked count N(X)≤P(ceil(log₂(X+1))) holds also in translated intervals of length 2^m−1. More precisely for a fixed prefix u of length l, let P_u(m) count its distinct length-m followers in the tail language. In a translated interval of length 2^(l+m)−1 the number of observed states whose subsequent word begins with u is at most the corresponding follower count in the whole orbit language, since the combined word fixes the residue modulo 2^(l+m). One must exclude the finite initial prefix when using Ω's follower count. This retained-prefix version links the older factor-complexity occupancy theorem to (2), which prices the literal prefix rather than averaging all words together. An ordinary shift-invariant language entropy or a one-letter tilt cannot replace the whole cylinder equation.

## 4. Boundary and next tests

A Bernoulli measure with probability of 1 equal to (2^d−1)/(2^d−(2/3)^d) satisfies (1) for every d>0. Hence the equation alone is consistent; it cannot prove convergence, normality, or existence of an escaping integer. The point is that a physically escaping orbit with positive occupation exponent would have to generate such a conformal measure *on its particular tail language*, not merely admit an arbitrary model with the right frequency. The most promising sharpening is to constrain the cylinder solution by arithmetic residues at odd inputs, or by the rare-event/forbidden-pattern occupation bounds. In the low-complexity lane the older [record-entropy proof](https://github.com/eliottcassidy2000/math/blob/main/research/erdos-collatz-record-height-factor-entropy-automatic-state-bound.md) already excludes critical-density linear factor complexity, so we do not claim that as new. The new part is the full critical cylinder law (including a convergent critical series) and its uniform negative-discrepancy bound.

As a typed bridge to dynamics, (1) is the dual of a weighted composition operator associated with the marked parity shift; (4) is its exact multiplier cocycle. It is derived from physical occupation and the ratio of consecutive integer heights. It is not a quasi-RH, a stationary Bernoulli law on an individual orbit, or an identification with an absolute shtuka.
