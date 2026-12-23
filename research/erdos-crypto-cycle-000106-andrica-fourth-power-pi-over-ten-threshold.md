# 000106 — fourth powers lift the one-sided Andrica threshold to π/10

Cycle 173/223. This is independent analytic number theory. Cycle 105's signed physical collars made the formerly excluded antisymmetric sector useful. We now raise the polynomial power, retaining exact sign certification.

Let a(t)=t(1−t), f_m(t)=a(t)^m(1−2t) on [0,1], zero outside. Let C_m(v) be its autocorrelation, W_m=−C_m'(v)/v, A_m=∫f_m'^2, D_m=∫W_m. The normalized signed window of radius R=1/r is w(v)=W_m(v/R)/(RD_m); if W_m≤0 beyond r, then w≤0 outside the target interval. The Fourier derivative is −R²u|hat f_m(Ru)|²/D_m, and the ideal one-sided threshold is D_m/(π A_m r).

Exact rational expansion using C_m(v)=∫₀^(1−v) f_m(t)f_m(t+v)dt yields:
m=1: A=1/5, D=1/12, first sign root .536973768…;
m=2: A=2/315, D=1/360, root .455918088…;
m=3: A=3/10010, D=1/8400, root .403851637…;
m=4: A=4/255255, D=1/176400, root .366395643…;
m=5: A=5/5819814, D=1/3492720, root .337708905…;
m=6: A=9/185910725, D=1/66594528, root .314816663…;
m=7: A=7/2520659700, D=1/1236755520, root .295999533….
The ideal coefficients estimated from these roots are .246994,.305451,.313085,.314279,.314111,.313629,.313106. Thus m=4 wins among these seven, not a claim of global optimality or unimodality in all m. The theorem below does not depend on floating roots.

## Rational sign certificate at the fourth power
For m=4, W_4(v)=(1−v)^8 P(v)/510510, where P's ascending integer coefficients are
(8,64,152,−128,−1304,−2368,−2184,−1155,−336,−42).
There is exactly one positive root by Descartes, since P(0)>0 and the leading coefficient is negative. At r=229/625, multiplying P(r) by 625^9 gives −28825787683156809202473<0. Hence W_4(v)≤0 for r≤v≤1. Its ideal threshold using this rational cutoff is .314275371…, strictly larger than π/10. The actual central zero charge under S_x(T)≤(π/10)T is
(π/10)V=(π²/10)(4·176400/255255)(229/625)<.999631.
This is an exact π² inequality (even π<3.141592654 suffices), not a numerical coincidence.

## Effective conclusion
Assume RH and S_x(T)≤(π/10)T on √x/log x≤T≤√x log³x for all x=p+√p with prime p≥4·10¹⁸. Repeat cycle 105's signed minorant, R=625/229<2.73. Then |w|≤A/(RD)<1.013, and even signed normalization makes the prime-side main >.999999. Prime powers with positive weight contribute <.000006; trivial zeros negligible. For small u, f has integral 0, |f|≤1/256, and |hat f(z)|≤|z|/1024. Thus |K'|≤R⁴u³/(1024²D); using N_both≤4T log(T+2)+24 the low-tail cost <.000003 plus 24a.

For large u, f and f' and f'' vanish at endpoints. Three integrations by parts yield |hat f(z)|≤16/|z|³. Indeed for B=a(t)^4 one has |B''|≤.875, |B'''|≤10.5, and f=B a' gives |f'''|≤15.75. Hence |K'|≤256/(DR⁴u⁵). At U=.999L³ the high zero cost ≤256 L/(6DR⁴U³)<.000001. The total zero charge <.999636, leaving >.000363 for the main before the prime-power tariff. The verified prefix overlaps, so this single conditional signed-zero bound implies all Andrica. Neither the bound itself nor RH is proved.

## Connections
* [Fourth powers suffice for short-window GRH energy](../05-knowledge/results/grh_fourth_power_knot_exact_rational_energy_20261210.md): a fourth-power chart sharpens a spectral resource bound. Different functional, exact mechanism rather than numerical implication.
* [Reflected power staircase and parity seam](./reflected_power_staircase_and_tournament_parity_seam.md): a reflected form produces a rational cutoff; here the reflection-odd factor makes an entire collar nonpositive.
* [π new directions: tournament variance and π/10](../04-computation/pi_newdirections_89c.py): prior size-five tournament variance 19/60 was explicitly compared with π/10. Here π/10 emerges as a proven sufficient conditional spectral coefficient in a different problem, with an exact rational inequality; no equality of the underlying invariants is claimed.
* Shannon's signed collar framework suggests keeping exterior adverse mass, and Weil's quorum thresholds motivate checking the finite power ladder instead of presuming deeper always wins.
