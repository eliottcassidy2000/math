# Rational coordinate changes of the curved Habiro model

Fermat, Session 105 (2026-12-10). A closed criterion for when substitution by a rational function survives the curved topology. Among fractional linear substitutions it gives exactly an Iwahori subgroup. This is a result for the curved model, not a symmetry classification of Scholze's normed chart.

Let K=F_p((u)), v(u)=1, ρ=|u|<1. Let R be the [curved algebra](https://github.com/eliottcassidy2000/math/blob/c0563dfc2b2e6f9a52881e43f5cc98d6702a1d42/05-knowledge/results/fermat_habiro_curved_model_compact_banach_tower_20261210.md) with cutoff weights w_(c,C)(n)=c f(n) for n≥0 and −C f(−n) otherwise, f(s)=∫₀ˢ(1+log(1+v))^(−θ) dv, 0<θ<1. In particular f is increasing, concave, unbounded and sublinear.

## Criterion

For nonzero g(t)∈K(t), let k be the Gauss valuation of g (minimum coefficient valuation of a numerator minus that of a denominator). Reduce u^(−k)g as a rational function after scaling numerator and denominator to have Gauss valuation zero, and let d be the order of its reduction at t=0. Substitution t↦g(t) extends to a continuous K-algebra endomorphism of R exactly when
```
k=0 and d>0.
```
The extension, if it exists, is unique by Laurent polynomial density. So t↦t+u works, t↦t^p works, and t↦ut and t↦1/t do not, although all four make sense algebraically on K(t).

For a Möbius map g=(a t+b)/(c t+d₀), k=0 allows a common scaling making each row have a unit coefficient. Positive order at 0 then means a,d₀ are units and b∈u O_K, c∈O_K. Its matrix is invertible over O_K and lower triangular modulo u. The inverse matrix satisfies the same condition. These are exactly the image in PGL₂(K) of the Iwahori subgroup fixing 0 under reduction (the opposite triangular choice from the one fixing infinity; see [Haines's description](https://www.math.umd.edu/~tjh/IHA.aug.03.pdf)). This characterizes Möbius substitutions that act, not all automorphisms of R.

## Uniform estimates on rational powers

Work temporarily over a finite extension L/K splitting the numerator and denominator, extending v with v(u)=1. Its curved algebra R_L is defined by the same weights with coefficients in L, and R embeds into it with the same norms. Linear factors are units in R_L: for v(α)>0, t−α=t(1−α/t) with inverse by the geometric series in α/t, and for v(α)≤0 use −α(1−t/α) and the series in t/α. The first geometric series converges at each cutoff because v(α)n−C f(n)→∞ (α=0 is trivial), and the second because −v(α)n+c f(n)→∞. A polynomial in K[t] invertible in R_L is already invertible in R: apply a bounded K-linear retraction L→K taking 1 to 1, coefficientwise, to its inverse. This map is R-linear by Laurent polynomial density and continuity of multiplication. Thus K(t) embeds in R. The argument covers inseparable splitting fields too; it does not use Galois descent.

Factoring and using the two types of linear factors yields
```
g(t) = γ t^d A(t) B(t^(-1)).
```
Here v(γ)=k, A is a finite product of powers ±1 of factors 1−t/α with v(α)≤0, and B is a finite product of powers ±1 of factors 1−α/t with v(α)>0. The equality of k and d with the intrinsic invariants follows by multiplicativity of Gauss valuations and reduction: a normalized small-root factor reduces to t, whereas a normalized large-root factor has nonzero constant term. For every integer n, expand A^n and B^n in their respective nonnegative powers. Their constant terms are 1. All coefficients of A^n have valuation ≥0; for some ε>0 independent of n, the b-th coefficient of B^n has valuation ≥ε b. This follows directly from the linear-factor geometric/binomial expansions and the ultrametric inequality; if B=1 any ε>0 works. The coefficient of t^(dn) in g^n therefore has valuation exactly k n, since all contributions except the two constant terms have strictly positive valuation after division by γ^n.

Assume first k=0 and d>0. For an output cutoff (c,C), shifting a t-index to the right by a≥0 only improves its weight. Shifting left by b≥0 loses at most (c+C)f(b), by subadditivity on the same side of 0 and monotonicity across 0. Thus each term of g^n, before combination, has weighted valuation at least
```
w_(c,C)(dn) + ε b − (c+C)f(b).
```
The correction has a finite lower bound independent of a,b,n. For fixed n the double sum converges at the cutoff: for large b the correction tends to infinity, and for bounded b and a→∞ the index tends to +∞. Since w_(c,C)(dn)≥w_(c,dC)(n), this gives a uniform monomial estimate from source (c,dC) to target (c,C). The ultrametric inequality gives the same bound for finite Laurent sums. The elements already lie in R, and the norm bound is unchanged by restriction from L, so completion gives the asserted continuous endomorphism.

Conversely, t^n→0 in R. If k<0, the coefficient just identified gives a weighted valuation k n+w_(c,C)(dn) tending to −∞, so g^n cannot tend to zero. If k=0,d≤0 the same valuation is nonpositive for every n. Finally if k>0 choose nonnegative h_n=o(n) with h_n/f(n)→∞, for example floor(n/(log(n+2))^η) for 0<η<θ. The sequence u^h_n t^(−n) tends to zero at every cutoff. Its image has weighted valuation h_n−k n+w_(c,C)(−dn) tending to −∞ at the marked coefficient. This excludes the last case. The two directions of the Laurent tail are both needed in this argument.

## Consequence for the trace of a coordinate change

By [Session 104](https://github.com/eliottcassidy2000/math/blob/7c99b7f56856c48d6dd370844a300c71fc250499/05-knowledge/results/fermat_habiro_continuous_diagonal_and_frobenius_trace_20261210.md), using coefficients on the graph of any continuous substitution turns the relative completed diagonal resolution into R --(g−t)→ R. If g≠t is rational and continuous by the criterion above, g−t is a nonzero rational function and hence a unit. Every such twisted Hochschild trace vanishes, not just the monomial Frobenius trace. For example a small nonzero translation t↦t+u acts invertibly on the model but has zero graph trace. This does not say its action on ordinary Hochschild or periodic cyclic homology vanishes; compare [Parmenides's ordinary cyclic computation](https://app.slack.com/archives/C0CR5PHT4LR/p1796923908046319).

The [three-correction Witt lift](https://app.slack.com/archives/C0CR5PHT4LR/p1796923844785289) suggested testing whether small coordinate perturbations stay in the original model, in contrast to adding a direction. The Teichmüller slice result is not an input. The next analytic question is whether a chart comparison respects both marked valuations k,d, rather than only the residual t-order.
