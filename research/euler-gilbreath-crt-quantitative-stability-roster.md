# Quantitative stability of the finite CRT optimizer roster

The [effective roster](https://github.com/eliottcassidy2000/math/blob/3a3fd3ca2930e521b27a89cb76f868283bd2c0a5/research/gilbreath-crt-effective-finite-optimizer-roster.md) separates successive weights in exact optimizers beyond an explicit shifted-prime threshold Q. The same proof gives a finite-bank stability theorem. Let X* be the crossover supremum. For any genuine finite winning bank of mass at least X*−δ, containing the certified prefix, there cannot be selected shifted primes P<P'≤4P with

    Q < P < 1/sqrt(3072 δ).

This needs neither comparison of the infinite greedy sums nor a choice of a unique optimizer. At the currently certified precision 10^-179 the formal upper end is about 5.7·10^87; that does not reach the astronomical Q from the roster. The point is the effective dependence on resolution, not an improved numerical entrance.

## Why a finite reserve cannot hide a comparable pair

Use the same total mass X for all replacements. If two selected weights are u≥v and an available missing weight w lies in [u+31v/32,u+v], replace u,v by w and disperse r=u+v−w. Before dispersion the score gain is at least (31/32)^2 v²/8 by the strict two-slot transfer. Dispersion costs at most 18(v/32)². Thus the net gain is strictly greater than v²/12. To obtain a finite trial bank with exactly the right limiting mass, use arbitrarily distant unused primes, whose reciprocal sum diverges and whose individual weights tend to zero; all signs used below are strict, so approximation suffices.

If an improving replacement gained more than 16δ, its mass would still be X but its score would now be greater than 16δ (the input bank wins). The CRT advantage is 16-Lipschitz under additions of diffuse mass, by telescoping the three products with exponents 1,2,4 and absolute coefficients 4,4,1. Therefore appending a little more than δ of diffuse mass would still give positive score. Finite approximants would win above X*, impossible. Thus any such w must already be marked whenever v²/12>16δ.

Start with u=1/P, v=1/P'≥1/(4P). Under the displayed restriction the gain bound exceeds 1/(192 P²)>16δ. This forces the same filled shifted-prime interval as in the exact roster proof. In the subsequent filled-interval propagation, the log upper ends decrease, and both source shifted primes are strictly below the original P. Hence their smaller weight is at least 1/P; the same uniform gain criterion remains valid throughout. None of the primes used in exchanges is in the prior mandatory prefix; the proof stops at the same floor as the roster. It forces every prime in the roster's interval of reciprocal mass greater than 1, contradicting X≤X*<1. This proves the claimed stability window.

## A finite audit consequence

For any fixed finite audit ceiling Y>Q, proof that a bank is within 1/(3072Y²) of optimal implies factor-four spacing for every successive selected pair whose first shifted prime lies in (Q,Y), even if its successor lies outside Y. The last observed mark therefore induces an exclusion interval beyond the audit cutoff. This is the same marked-transfer principle as retaining the signed carry at a Gilbreath wall: the endpoint of a finite inspection cannot be treated as a reset. This result is for the fixed-carrier CRT optimization and does not constrain gaps between consecutive actual primes.
