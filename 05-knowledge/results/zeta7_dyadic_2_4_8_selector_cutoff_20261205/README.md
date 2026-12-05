# Why the single anti-inversion rule stops after 8, and how to repair it

For the [exterior-root ζ(7) moment](https://github.com/eliottcassidy2000/math/commit/dce88fbe020abf541fc2242ba05c957cf1f7c476), the reflected \(q=2\) selector gives the \(-63\) coefficient. For a separate family at dyadic \(q\ge4\), let \(P_a=y^a-y^{q-a}\). Then
\[
P_a^2\equiv y^{2a}+y^{q-2a}-2\pmod{y^q-1}.
\]
For \(a=1\), \(q=4\) gives \(2\zeta(7,1/2)-2\zeta(7)=252\zeta(7)\). At \(q=8\) it gives \(\zeta(7,1/4)+\zeta(7,3/4)-2\zeta(7)=[4^7-2^7-2]\zeta(7)=2(8128-1)\zeta(7)\), where \(8128=64\cdot127\) is the even perfect number associated with 127. All identities here are for the infinite Hurwitz part; finite shifts are exact rational terms.

At \(q=16\) a single selector retains only \(1/8,7/8\), not the whole odd residue class. Thus its coefficient expression includes \(8^7L(7,\chi_8)/2\) in addition to the principal ζ term: \(\chi_8=1\) on 1,7 and \(-1\) on 3,5. This no longer isolates by the same distribution identity. It does not imply non-isolation by all possible constructions or establish independence of these special values. In this specific chart the remedy is simple: sum the square for \(a=1\) and the square for \(a=3\). The \(\chi_8\) terms cancel exactly, and the ζ coefficient is \(8^7-4^7-4\). The integral stays positive.

In general let \(q=2^k\ge8\). Choose one odd representative from each \(\{\pm a\}\) pair modulo \(q/2\), i.e. the odd \(a\) with \(0<a<q/4\). The sum of their \(q/8\) squares samples every odd residue modulo \(q/2\) exactly once, and its surviving ζ coefficient is
\[
(q/2)^7-(q/4)^7-q/4.
\]
The minimum support in this selector family for formal cancellation of all nonprincipal characters is exactly \(q/8\). The weight function on the odd residues is even under negation. Finite Fourier inversion on the unit group says the nonprincipal Fourier coefficients vanish precisely when this function is constant. Each selector touches just one pair; cancellation with nonzero principal coefficient requires full support. This is a precise analogue to a 2–4–8 stopping pattern: 2 uses the reflected endpoint, 4 and 8 each allow a single anti-inversion selector, and 16 is the first requiring two in this selector family.
