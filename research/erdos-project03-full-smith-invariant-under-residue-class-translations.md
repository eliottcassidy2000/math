# Whole raw Smith profiles are invariant under independent residue-class translations

**Proved.** Complement the [square-bank reflection law](https://github.com/eliottcassidy2000/absolute-shtuka/blob/59e6228edeea7da621144d20d51cfac6ca9bc74e/research/heraclitus-project03-raw-smith-reflection-binomial-defect.md). In a complete Q-mode packet, the entire Smith list, not just its maximum, is independent of the choice of one integral representative per Fourier residue modulo Q. More generally, any (possibly tall) bank may translate **each residue class rigidly by an independent multiple of Q** without changing its full Smith profile.

Write the input as polynomials P_i(Y) with coefficients in the DVR R, deg P_i≤D. Let zeta have order Q and put
```
F_c(Y)=Σ_i zeta^(ci) P_i(Y).
```
The raw outputs for phases r≡c mod Q are F_c(LX+r). Choose arbitrary integers δ_c divisible by Q, and translate every selected phase in class c by δ_c. Define a change of input variables
```
P'_i(Y)=Q^(-1) Σ_c zeta^(−ci) F_c(Y+δ_c).
```
This preserves the degree cap. More importantly it is integral: subtract the original inverse Fourier expression for P_i(Y); every difference F_c(Y+δ_c)−F_c(Y) is coefficientwise divisible by Q, so the division causes no denominator. The inverse is the identical construction with all δ_c negated, because the Fourier-coordinate change is exactly translation of F_c separately. Thus this is an R-linear automorphism of the finite free module of input coefficients, over the original characteristic-zero DVR, with integral inverse. It induces automorphisms modulo every precision as well.

Reading P' at the original phases produces exactly the translated raw outputs of P, with no row mixing needed after the natural phase correspondence. Hence the two raw maps differ by a unimodular column operation and have identical Smith lists.

For a square bank with one phase per residue, any two choices of representatives differ by such translations. Consequently the entire profile can be studied on the canonical phases 0,1,…,Q−1, even when L is much larger than Q. The reflection defect example at Q=3,L=3,D=3 is therefore intrinsic to the degree and packet, not to the chosen lifts of its three phase representatives. For tall banks the theorem removes one translation freedom per residue class, preserving relative differences; it does not claim invariance under moving each phase individually.

The reason full-packet Fourier inversion is integral *after subtracting the old variables*, whereas generic inverse Fourier reconstruction loses v(Q), is that the marked residue class now supplies the exact divisibility used before division. This is another example of [marked lattice gluing](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-integral-lattice/README.md). No global descent or Skolem conclusion is asserted.
