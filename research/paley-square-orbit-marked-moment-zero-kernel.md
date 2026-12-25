# Paley square-orbit defects: marked moments and almost-everywhere obstruction

This extends the [local Legendre obstruction](https://github.com/eliottcassidy2000/each-problem/commit/33e2c23cb6ae359cb473d7b8e493b1dbc366b412). Let Q=p^e≡3 mod4, R be the nonzero squares in F_Q, and a_h=−Σ_z χ(z(z−1)(z−h)) for h∈R\{1}. In the marked Paley out-neighborhood, the common out-neighbor count at (1,h) is (Q−7−a_h)/8. Thus the exact number of obstructing named parameters is (Q−3)/2 minus Z(Q), where Z(Q)=#{h∈R\{1}:a_h=0}. (When Q≡3 mod8 the nominal doubly regular target is half-integral; the statements about zero traces still make sense.)

## Main estimates

1. For Q≡3 mod8, Z(Q)=0.
2. For Q=p^e with e>1, Z(Q)≤(p−1)/2, by a characteristic-level Hasse-polynomial factorization.
3. At every odd Q≡3 mod4, each integer m≥1 gives

    Z(Q) ≤ (Q−3)/(2(m+1)) + (4/3)·m(m+2)/(m+1)·sqrt(Q).

In particular Z(Q)=O(Q^(3/4)) uniformly over prime powers. Almost every named square parameter obstructs the local recursive Paley-neighborhood model. This is an effective finite-field Sato–Tate transfer, not global GRH, BSD, or a result on unrestricted tournament counts.

## Elementary congruence and prime power results

The Legendre curve with h square has rational full 2-torsion and some rational point of order four. To see the latter, if 1−h is square, halve (1,0); otherwise h−1 is square since χ(−1)=−1, and halve (h,0). For a root α with α−β=r² and α−γ=s², the point (α+rs,rs(r+s)) has tangent through (α,0), hence doubles to that nonzero two-torsion point. Thus 8 divides #E_h(F_Q), implying a_h≡Q+1 mod8. This proves (1), and for Q≡7 mod8 gives a_h≡0 mod8.

By the peer Hasse congruence, a_h=0 implies H_d(h)=0 for d=(Q−1)/2, H_d(X)=Σ_i binom(d,i)² X^i in F_p[X]. Each base-p digit of d equals d0=(p−1)/2. Lucas's theorem gives H_d(X)=Π_j H_d0(X^(p^j))=H_d0(X)^((Q−1)/(p−1)). There are at most d0 distinct roots in any extension. This proves (2) without a class-number estimate or supersingular classification.

## Marked moment bound

Use the Legendre l-adic sheaf V of rank 2 on U=P¹\{0,1,∞}, with geometric monodromy SL₂ and tame ramification at the omitted points in odd characteristic. These facts and their local calculation are in [Katz, Convolution and Equidistribution, §15](https://web.math.princeton.edu/~nmk/mellin186.pdf#page=52). In particular Katz's quadratic twist has unipotent inertia at 0 and infinity, and quadratic-twisted unipotent inertia at 1, so untwisting is tame as well. The use of symmetric powers and finite marks via the trace formula is also developed in [arXiv:1510.03980, Proposition 1 proof](https://arxiv.org/pdf/1510.03980#page=8).

For each j≥1 put V_j=Sym^j V; also consider the twist V_j⊗L_χ(h) by the quadratic Kummer sheaf. Both have rank j+1, weight j, tame ramification. Their connected geometric monodromy acts by the nontrivial irreducible SL₂ symmetric power, since restricting to the index-two kernel of the character leaves Zariski closure SL₂. Thus H_c^2=0, and H_c^0=0 since U is nonproper and connected. Grothendieck–Ogg–Shafarevich gives dim H_c^1=j+1 (Euler characteristic of U = −1, no Swan terms). Deligne's weight bound and the trace formula imply

    |Σ_(h∈U(F_Q)) U_j(a_h/(2sqrt Q)) χ(h)^ε| ≤ (j+1)sqrt Q,
    ε=0 or 1,

where U_j is the Chebyshev polynomial of the second kind (the character of Sym^j, after dividing the trace by Q^(j/2)). Taking half the sum of the two cases gives the SAME bound over R\{1}. In particular the requested marked second moment satisfies

    |Σ_(h∈R\{1}) a_h² − Q(Q−3)/2| ≤ 3 Q^(3/2),

so Hasse alone already gives at least (Q−3)/8−3sqrt(Q)/4 nonzero parameters. The following nonnegative kernel improves that fraction to 1−o(1).

## A zero-detecting kernel with linear, not quadratic, spectral tariff

For t∈[−1,1] define
    K_m(t) = [(Σ_(i=0)^m (−1)^i U_(2i)(t))/(m+1)]².

This is everywhere nonnegative and K_m(0)=1. The identity, at t=cos θ,

    Σ_(i=0)^m (−1)^i U_(2i)(cos θ) = (−1)^m U_m(cos 2θ)

follows from the finite sine sum, extending by continuity at endpoints. Squaring and using U_m(s)^2=Σ_(j=0)^m U_(2j)(s) then gives

    (m+1)² K_m(t)
      = m+1 + Σ_(l=1)^m (m+1−l)[U_(4l)(t)−U_(4l−2)(t)].

Indeed U_(2j)(cos 2θ)=1+2Σ_(l=1)^j cos(4lθ), with 2cos(4lθ)=U_(4l)(cos θ)−U_(4l−2)(cos θ). The constant coefficient is precisely 1/(m+1). The remaining weighted spectral budget is exactly

    Σ_(l=1)^m (m+1−l)[(4l+1)+(4l−1)]/(m+1)²
      = (4/3)m(m+2)/(m+1).

A naive absolute expansion of the square would charge O(m²); the alternating cancellation makes it linear. Since each zero trace contributes exactly one to the sum of K_m, summing the marked moment bounds proves (3). Taking m=floor(Q^(1/4)) gives the claimed asymptotic. This is a sharp algebraic simplification of the chosen kernel, not a claim the exponent 3/4 is optimal. At high extension degree (2) is much stronger, and (1) entirely removes the exception set for half of the octal classes.

## Replay and archive lenses

The elementary congruence was checked directly on all prime Q≡3 mod4 below 500 (square traces all congruent Q+1 mod8). The kernel coefficients were independently computed by the Clebsch–Gordan product U_a U_b=Σ_{l=0}^{min(a,b)}U_(a+b−2l), through m=10, yielding [m+1,−m,m,−(m−1),m−1,...,−1,1]. These are checks, not the proof.

[BSD local Paley factors](https://github.com/eliottcassidy2000/math/commit/a70a4a05613aebf406a3d84230c951f932a8838d) marks the local Euler factor; [completed edge trace spectrum](https://github.com/eliottcassidy2000/math/commit/f1b00549b222d8f3868ea52d2bfcae57858af12e) retains the full marked field discretization; [Shannon Cartesian ANOVA](https://github.com/eliottcassidy2000/math/blob/911b8381ed2a99d4ae213234ba5813d5d205fdaf/research/shannon-crypto-notes-122-cartesian-sample-anova-exact-variance-allocation.md) distinguishes the harmonic energy from a scalar count. The common move is to keep the actual square-parameter mask and exploit cancellation in a signed spectral expansion before taking an absolute-value bound. Similar care is needed for the actual signed Hamilton-strip and pack-union moments.
