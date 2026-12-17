# Exact whole-shell error for the finite-window spine bridge

Let the [critical partition](https://github.com/eliottcassidy2000/math/blob/a89cf6d357dcb04741f14e5166cb755445d0a64c/research/weil-project03-shrinking-mark-rare-load-finite-partition.md) have position coordinate in [0,d], so that a piece of size a has an Exp(a) position conditioned to lie in [0,d]. For 0<q<d, retain only positions in (q,d], keeping all retained sizes and positions. Compare that entire configuration to an unconditioned Poisson process on a>0, q<v≤d, with intensity 2 exp(−av) da dv. Set α=q/d and β=1−α. For q≥2 the total variation distance is exactly

    2β(1+β²) exp(−2β) / [q(1+2/d)]
      + exp(−q) [2(d−q)+(d−q)²]/(2d+d²).

Here total variation is the supremum difference of probabilities. The two terms are respectively the excess near small residual mass and the singular event that every piece is in the retained strip. In particular for fixed 0<α<1 the error is O(1/d). The statement also applies to the entire late residual-mass path, including its initial value, since the comparison likelihood depends only on that value and the singular event is visible there.

This is the terminal-window counterpart of the [exact infinite PD residual semigroup and TV error](https://github.com/eliottcassidy2000/absolute-shtuka/blob/8dc5634b07b10853a3b124502d5c066788680fa0/sources/project03-marked-spine-exact-residual-semigroup-and-variation.md), not an identification of different orders of limits. The [tilted-interior theorem](https://github.com/eliottcassidy2000/math/blob/db681d7e42abe67d814088a2965a6be127b00a96/research/gauss-project03-large-total-spine-two-scales-marked-pd-and-gamma.md) and the [distant-shell gamma law](https://github.com/eliottcassidy2000/abstract-structures/blob/5a286fc8560c2a381288d5d39c68d5b23f04db33/research/project03-marked-pd-distant-shell-gamma-law.md) use different windows.

## Configurations and the exact likelihood

Multiplying the mass and position densities of a piece gives 2 exp(−av) da dv up to the global total-one constraint. Introduce an auxiliary common rate h>0 on the entire window: take independent Poisson strips with intensity 2 exp(−a(v+h)) da dv, and disintegrate at total one. The additional weight exp(−h) is then constant, so this recovers the critical partition. The unnormalized near-strip mass measure has atom one at 0 and density e^(−hs)(2q+q²s) for s>0, by the convolution identity in the critical law. The corresponding whole-window measure at total one is e^(−h)(2d+d²). On the late strip the auxiliary h can then be removed: relative to the comparison Poisson law, stripping the Poisson normalization on (q,d] costs (d/q)², and exp(−h m) cancels the other h factors at fixed total one. Thus for a late configuration of mass m<1 the likelihood is

    L(m) = (1+2/q−m)/(1+2/d).

For m>1 the bridge likelihood is zero. For m=1 the near strip is empty: its singular bridge mass is the ratio of the late-strip density at one to the whole-window density there, namely exp(−q)[2(d−q)+(d−q)²]/(2d+d²). The unconditioned comparison law has no atom at m=1. The m=0 atom is already included in L.

Under the comparison law Y=q m has Laplace transform ((1+αs)/(1+s))², directly by integrating the late-strip intensity. Equivalently Y is a sum of two independent variables, each zero with probability α and Exp(1) with probability β. This is a statement about the late total; it does not identify the physical jumps with the two auxiliary variables. Its strict survival is e^(−y)[1−α²+β²y] for y≥0. The excess likelihood is positive exactly for Y<2β; q≥2 ensures this lies below the conditioning wall m=1. Its integral is

    E[(2β−Y)_+] / [q(1+2/d)]
      = 2β(1+β²) exp(−2β) / [q(1+2/d)].

Add the positive singular atom to get the whole-configuration TV. The residual-mass path is a function of the configuration; evaluating its initial mass recovers the statistic that attains this upper bound, hence equality. As d→∞ at fixed q≥2 the formula tends to 4e^(−2)/q+e^(−q), matching the infinite-window result. At fixed α, q m therefore approaches the two-Bernoulli exponential mixture rather than a pure Gamma law: it has limiting empty-shell mass α².

One retained interface statistic suffices for the TV calculation even when the whole shell is observed. This is an exact limiting-process calculation, not a control of finite banks, actual prime runs or a Lean dependency.
