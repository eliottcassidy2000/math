# Exact split-Witt recursion: the old relation terms can come back

The [two-axis first-cut rule](https://github.com/eliottcassidy2000/math/blob/053a2235ec622cfe39fee6f4493301a9b5d74258/research/project11-split-witt-exact-two-degree-budgets.md) describes the relation-product space R in a split linear Witt chart: a monomial of relation weight d and surviving weight y belongs exactly when d≥1, y≤k, d+y≤2k. The [released recursion](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/efefbbd2a8412928ebe6e649964f1e05a4f5bcb9/Integration/Vanishing.lean#L135-L163) allows old-stage polynomials alongside the relation terms as witnesses. This creates a second kind of relation term.

Let E_j be the old stage, C_j the new two-cap output cut, M the multiplier monomial space (standard normalized weight at most k), and q the coordinate quotient by R. Inside standard weight at most k, q deletes exactly the monomials having d≥1. Define H_j as the span of the monomials of d≥1 and standard weight at most k that pass at least one earlier τ cap. For j=0 put H_0=0. Let L_j be the part of E_j supported on d<1.

## Exact no-further-loss recurrence

At every stage E_j=H_j⊕L_j. Each earlier output cut admitted its entire d≥1 sector: those monomials already belong to R, so set all witnesses except the relation-product witness to zero. Conversely all old polynomials are supported in the union of the earlier cuts. Thus their high-D components are already known and splitting them off costs no coefficient data.

Let S_j be the monomial span of the products of an H_j monomial and an M monomial that have surviving weight y>k. This is exactly q(H_j M), since their relation weight is already ≥1 and their total weight is at most 2k. Identify q(C_j) with the d<1 part of C_j. Then
```
L_(j+1) = L_j + [ q(C_j) intersect intersect_f
                     ( q(U_jf M) + q(L_j M) + S_j ) ].
```
Each membership concerns the same output. This identity follows by putting the known R on both sides of each membership test and taking its quotient. A polynomial in q(C_j) has a literal low-D representative satisfying the two caps; the computed membership lifts for that representative because R is already included. There is no need to retain arbitrary old high-D coefficients, but **the support spill S_j must remain**. The quotient is a linear observation, not a ring quotient: multiplying after discarding an old term can lose one of those spill monomials.

The factor multiplier menu in q(U_jf M) may safely be restricted to weight ≤min(k,2k−deg_1(U_jf)) for the membership test, ignoring identically zero factors. The fresh output, the relation products and the other old products have total weight ≤2k, so a larger nonzero product cannot cancel. Keep the surviving cap and the original τ cutoff separately.

## An allowed-prime example where the spill changes the scalar

Use k=4, p=5, two variables X,D with relation D=0 and τ=(1/4,1/4). Use standard degree in the displayed ordinary head variables (their corresponding lifted powers have normalized weight one at every depth). Set the first-stage factor powers to
```
(1+D^4)^3,    X^4,    (X+1)^4       with γ_0=1.
```
The first factor has degree 12>2k, so only its zero multiplier can occur and the first output is forced into R. Every high-D output monomial in that cut is available, so E_1=H_1 and the old scalar vanishes on D=0.

At the next stage use
```
U_1=(X+D X^3)^2,    U_2=(X+5)^2,    U_3=1,    γ_1=1/2.
```
The factor U_2 reduces to X² and the third is harmless. The fresh output X² is legal:
```
U_1 − X² = 2 D X^4 + D² X^6.
```
The first term is in R. The second is not: its surviving degree is 6>k. But it is an old product (D²X²)*X^4, with the first term an actual old polynomial and the second a legal multiplier. If one erases S_1, any U_1 multiplier must be constant since deg U_1=2k. Its nonzero D²X^6 coefficient then makes that multiplier impossible. The projected output would instead be forced to zero. Thus omitting S_1 changes the truth value of a scalar vanishing test, not only the dimensions.

For the original tuple premises take integer point (z,0) for positive z large with 5 not dividing z, and J=4 log(z+5). At the first stage the factor values are (1,z,z+1), pairwise coprime, and the sum of weighted logarithms approaches 2, above γ_0+1/k. At the second stage the values are (z,z+5,1), pairwise coprime, and the sum approaches 1, above γ_1+1/k. All underlying polynomials have degree ≤4 and bounded integer coefficients, all exponents are ≤4, and p>k. One may take M=1. In the genuine recursion X² has nonzero evaluation at this prime. This does not contradict existence of a different prime satisfying the released selector. Neither does it solve comparison of nonsplit or nonlinear charts.

The exact extra state is a support layer, not a second arbitrary polynomial module. It is analogous to a marked boundary in a tournament path construction: locally discarded terms can still pay a later compatibility condition, and the relevant carry is the part of their product that crosses the named boundary.
