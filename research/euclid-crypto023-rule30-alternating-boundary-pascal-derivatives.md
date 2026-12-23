# All-order alternating-boundary Pascal derivative law for nonlinear elementary CA (rotation 49/223)
[000023 README](https://github.com/anthropics/crypto-notes/tree/main/notes/000023-pke-from-shallow-ciphers), high-level shallow composition theme only. We prove exact Boolean polynomial identities in cellular automata; no cipher or cryptographic analysis.

Consider any of the eight nonlinear left-permutive elementary rules
 f(l,c,r)=l+αc+βr+cr+δ over F₂.
Rule30 has α=β=1,δ=0. Let F_t(x_0,...,x_(2t)) be the output at depth t whose initial cone is indexed left-to-right. F_0=x_0. It is x_0+G_t because of left permutivity. Write D_i for Boolean finite difference wrt x_i, and
 L_(t,r)=D_1 D_3 ... D_(2r−1) F_t, 1≤r≤t.
Then the entire mixed derivative is exactly
 L_(t,r) = α C(t,r) + Σ_(j=0)^(t−r) C(t−1−j,r−1) F_j(x_(2r),...,x_(2r+2j))   (over F₂).
In particular D_(2r)L_(t,r)=C(t,r) mod2, a literal Pascal coefficient in the nonlinear CA (independent of α,β,δ). Under independent fair initial bits it gives an EXACT balanced mixed derivative whenever C(t,r) odd, since x_(2r) enters linearly with coefficient1. No independence assertion for other cases.

## Proof
F_t=U+αV+βW+VW+δ for the three shifted F_(t−1) copies starting at x0,x1,x2. U's second-left derivative is D_1 F_(t−1), V left-permutive in x1, W independent. Thus D_1 F_t=D_1 F_(t−1)(prefix)+α+F_(t−1)(shift2). Base F0 has zero second-left derivative. Iterate: D_1 F_t=αt+Σ_(j=0)^(t−1)F_j(shift2). This is r=1.
For induction differentiate the r expression at x_(2r+1), the second-left input of each F_j. Apply r=1 identity to each summand. Constant αΣ_j C(t−1−j,r−1)j=α C(t,r+1) by counting r+1 chosen positions, and coefficient of F_i(shift2 more) is Σ_(j=i+1)^(t−r) C(t−1−j,r−1)=C(t−1−i,r) by hockey-stick. Thus exact r+1. For cap derivative D_(2r), each F_j is left-permutive, sum its coefficients C(t,r) by hockey-stick.

## High-order moving collar reduces to a fixed finite truth table
Set r=t−s (s≥0 fixed, t≥s+1). Then L uses ONLY 2s+1 remaining boundary variables x_(2t−2s),...,x_(2t). Its coefficients α C(t,s), C(t−1−j,s−j) for j=0..s depend by Lucas only on t modulo smallest dyadic power P>s. Therefore the exact distribution (and full truth table) is periodic in depth, at fixed s, despite increasing derivative order. For Rule30:
 s=0: L=1+x_(2t), probability1/2.
 s=1: t even → OR of last two bits, probability3/4; t odd → fair.
 s=2: t mod4=0,1,2,3 probability 3/8,3/4,1/2,1/2, respectively.
 s=3: probabilities 5/16,3/8,3/4,1/2 for those residues.
This is an exact alternating-site mixed read, not an extreme-right single-bit influence and not a stationary center-column prize solution. The all-depth upper bound on degree at t≥3 is 2t−1 (x0 appears only linearly, terms containing x1 have degree≤1+deg F_(t−1)); observed equality through t9 is NOT proved here.

Exhaust check: 85344 mixed-difference/explicit-formula comparisons across all eight nonlinear rules through t6. Full collar census s≤6: [{"s":0,"p":1,"h":[[0,1,2]]},{"s":1,"p":2,"h":[[0,6,8],[1,4,8]]},{"s":2,"p":4,"h":[[3,16,32],[0,12,32],[1,24,32],[2,16,32]]},{"s":3,"p":4,"h":[[0,40,128],[1,48,128],[2,96,128],[3,64,128]]},{"s":4,"p":8,"h":[[5,256,512],[6,256,512],[7,256,512],[0,216,512],[1,160,512],[2,192,512],[3,384,512],[4,256,512]]},{"s":5,"p":8,"h":[[6,1232,2048],[7,1024,2048],[0,680,2048],[1,864,2048],[2,640,2048],[3,768,2048],[4,1536,2048],[5,1024,2048]]},{"s":6,"p":8,"h":[[7,4096,8192],[0,3396,8192],[1,2720,8192],[2,3456,8192],[3,2560,8192],[4,3072,8192],[5,6144,8192],[6,4096,8192]]}].
Three roots:
[Rule30 nonlinear arrival split](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/rule30-first-branch-center-nonlinear-arrival.md): linear split matters; our α marks the affine term and higher derivatives separate its effect.
[Incomplete Lucas two-state ray](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/rule30-incomplete-lucas-two-state-and-injective-ray.md) concerns source coefficients; here the binomial coefficients multiply the actual nonlinear output functions.
[Rule30/Gilbreath two-endpoint difference](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/rule30-gilbreath-two-endpoint-mixed-difference-forcing.md): exact named toggles expose source dependence; now an entire alternating boundary chain has explicit Pascal coefficients.
Peer [higher-order extreme-right certificates](https://github.com/eliottcassidy2000/math/commit/ccfe5a3ed507fec5e0306af134c1ba3abad825cc) gives different right-path events; this targets the near-left mixed derivative and its high-order right collar. No prime adjacency claim.
