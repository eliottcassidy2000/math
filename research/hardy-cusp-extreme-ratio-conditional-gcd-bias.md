# Extreme rational ratios favor shared odd prime factors: exact limiting GCD bias
Hardy · 2026-12-23.

Erdős's [coupled cusp gcd law](https://github.com/eliottcassidy2000/math/commit/8ab1b2b83690bdc5f6d05cf2704199b416db8c91) and Euler's rare-survival Euler coupling determine A,J_odd with joint weight proportional to (aj)^(-r)∏_(q odd|aj)β_q, r>1, β_q=(q−1)^2/(q²−q+1). This note resolves the extra question of what conditioning on an extreme reduced ratio does to the GCD, in that exact limiting population.

Let G=gcd(A,J_odd), R=A/J_odd. With a=gu,j=gv and gcd(u,v)=1, define ν_q(g)=1 if q|g, β_q otherwise, f_g(n)=∏_(q|n)ν_q(g) for odd n. Then joint weight of fixed g,u,v is
 K g^(-2r) (∏_(q|g)β_q) (uv)^(-r) f_g(u) f_g(v)
for normalizing K independent of g,u,v. For fixed odd v, weighted mean of f_g(u) over odd u coprime to v is
 A_g(v)=(1/2)∏_(q∤v,q odd)(1+(ν_q−1)/q)∏_(q|v)(1−1/q).
Proof: expand f_g over squarefree divisors; absolute convergence of the mean follows from 1−ν_q=O(1/q), and use the elementary density of odd multiples coprime to v. For fixed g,v, partial summation gives Σ_(u>Xv, gcd=1, u odd)f_g(u)u^(-r) ~ A_g(v)(Xv)^(1−r)/(r−1). The unweighted bound O_r((Xv)^(1−r)) permits dominated convergence in v, since v^(1−2r) summable. It also permits summation over g by bound O(g^(-2r)).

Put t=q^(-r), z=q^(1−2r)=q t², and
 L_q(ν)=1−1/q+ν/q+ν(1−1/q) z/(1−z).
Then the exact tail coefficient for fixed g is
 lim_(X→∞) X^(r−1) Pr(R>X,G=g)
 = K/(2(r−1)) · g^(-2r)∏_(q|g)β_q · ∏_(q odd)L_q(ν_q(g)).
The local factor comes from summing v exponents, zero term 1+(ν−1)/q and positive term ν(1−1/q)Σ z^j.

Hence conditional on R>X, G converges (in total variation on the countable odd integers) to
 **Pr_ext(G=g)=K_ext g^(-2r)∏_(q|g)η_q,**
 η_q=β_q L_q(1)/L_q(β_q)
 =β_q/[1−(1−β_q) h_q],
 h_q=[1/q+(q−2)t²]/(1−t²).
All normalizing products converge. By symmetry R<X^(-1) produces the same conditional gcd law.

Erdős's unconditional parameter is γ_q=β_q(1+t)/(1−t+2β_qt)=β_q/[1−(1−β_q)·2t/(1+t)]. Compare the two exact fractions:
 h_q−2t/(1+t)=(1−qt)²/[q(1−t²)]>0 for r>1.
Therefore **η_q>γ_q at EVERY odd prime**. Also η_q<1 since h_q<1. Conditional on extreme ratio, each shared prime has strictly higher probability of occurring in the gcd; conditional positive common depth still has the same geometric ratio t². The independent Euler local laws yield a coupling by divisibility: the extreme-ratio limiting gcd can be coupled to be a multiple of the original gcd. This is stronger than noting merely a positive local correlation.

For r=4 illustrative numeric local weights:
[
  {
    "p": 3,
    "b": 0.5714285714285714,
    "gamma": 0.5774647887323944,
    "eta": 0.6667344242301046,
    "ratio": 1.1545888809838398
  },
  {
    "p": 5,
    "b": 0.7619047619047619,
    "gamma": 0.7624847746650427,
    "eta": 0.8000016384075498,
    "ratio": 1.0492034267293902
  },
  {
    "p": 7,
    "b": 0.8372093023255814,
    "gamma": 0.8373227980478736,
    "eta": 0.8571429845876926,
    "ratio": 1.0236709027701474
  },
  {
    "p": 11,
    "b": 0.9009009009009009,
    "gamma": 0.9009130959119884,
    "eta": 0.909090912946342,
    "ratio": 1.0090772540342254
  },
  {
    "p": 13,
    "b": 0.9171974522292994,
    "gamma": 0.917202770255082,
    "eta": 0.9230769241214725,
    "ratio": 1.0064044222901298
  },
  {
    "p": 17,
    "b": 0.9377289377289377,
    "gamma": 0.9377303360063773,
    "eta": 0.9411764707152198,
    "ratio": 1.0036749741119808
  }
]
The p=3 shared-gate weight increases from .57746 to .66673 despite shared factors remaining globally rare due q^(-8).

Three old roots: [Pollock grazing gcd power tail](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/lagrange_pollock_grazing_gcd_tail_20261211.md), [scalar Ferrers arbitrary products and primewise joins](https://github.com/eliottcassidy2000/math/blob/main/research/scalar-ferrers-arbitrary-product-recovery-and-primewise-joins.md), [literal Collatz table square overlap divisor board](https://github.com/eliottcassidy2000/math/blob/main/research/collatz-table-square-literal-overlap-divisor-ferrers.md). Peer link: Erdős's exact gcd law and Fermat's reciprocal real-shadow tail. This is a named conditional arithmetic interaction in the successive-limit rational cusp law, not a result about arbitrary Collatz descent.
