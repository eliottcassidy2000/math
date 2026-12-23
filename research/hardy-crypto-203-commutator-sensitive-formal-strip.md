# Three-shore nilpotent series: commutator-sensitive excess and exact clock minimax

Session 15/223, 000203, [source rate proof](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000203-tanner-codes-constant-rate/tex/rate.tex). Read intro, idea, rate, distance/girth and twist/minor passages. We focus on a standalone formal-matrix question, not a cryptographic construction or attack.

The source upper bounds all conjugations of a square-zero N_j by I+xN_i by degree 2. Let
c_ij = 2 if N_i N_j N_i≠0;
c_ij = 1 otherwise if [N_i,N_j]≠0;
c_ij = 0 otherwise.
Then the exact polynomial conjugation degree is c_ij (provided N_j≠0). Indeed (I+xN_i)N_j(I−xN_i)=N_j+x[N_i,N_j]−x²N_iN_jN_i. In characteristic two the signs change but the statement does not.

Fix q=p^e and ordered positive exponent gaps a_i summing to e, h_i=p^{a_i}, r_i=∏_{j>i}h_j. Put u_i(t)=I+t^{r_i}N_i. As in the source define B(x)=∏_i u_i(x_i−x_i^q) and W(x)=...B(x^{q²})B(x^q)B(x). Define cyclic coefficient b_ij=c_ij p^{distance(i,j)}, distance the sum of a_(i+1),...,a_j around the circle. For each monomial of each entry of W, its exponents satisfy
m_i ≤ r_i + Σ_{j≠i} b_ij m_j.
Proof: C_i=u_i(x_i^q)B u_i(−x_i) factors into conjugated j≠i factors. The nonconstant term of the jth factor contains x_j^{r_j}; its degree in x_i is at most c_ij r_i for j>i, c_ij q r_i for j<i. These are precisely b_ij r_j. Each factor has excess ≤0, so do their q-power-variable substitutions and products. Telescoping gives W=...C_i(x^q)C_i(x)u_i(x_i); the last factor has excess ≤r_i. This also proves the individual translation identity through the same coefficientwise argument: the substitution in x_i is legitimate since the other variables give locally finite factors. No claim of exact support for W follows from this upper bound, because products may cancel.

## Exact three-vertex path schedule
Use N_1=E_12, N_2=E_23, N_3=E_34 in 4×4 matrices. Pairwise conjugation degrees are 1 on the two path edges, 0 on the nonedge. Put the middle direction at phase 0 and the two leaves at phases 1≤x<y<e. The maximum of the three row sums of b is exactly
max(p^x+p^y, p^(e−x)).
For e≥3 the minimum over distinct phases is
- p^(a+1) when e=2a;
- (p+1)p^a when e=2a+1.
Proof: for fixed x it is optimal to set y=x+1. The first term then increases in x and the second decreases. At e=2a, x=a−1 gives p^(a+1), while x≥a gives a strictly larger first term and x<a−1 a larger second term. At e=2a+1, x=a gives (p+1)p^a, while x<a gives ≥p^(a+2)>(p+1)p^a, and x>a gives a larger first term. Domain bounds include e=3. This is exact for the defined row-sum tariff, not a lower bound on actual series degree.

The three-shore path has a genuine difference from a complete interaction graph: the two leaves may share near-antipodal addresses without a mutual cost. The optimum scales as O(sqrt(q)), independent of the number of formal series layers. This is a structural result about square-zero generators and their conjugation degrees.

Verification: 7,700 exact phase-pair objective calculations in 100 parameter charts p=2,3,5,7,11 and e=3..22; all minima agree. Proof covers every prime p and e≥3. No Lean build.

## Cross-session roots
- [Weil's mixed orbit commutator center depth](https://github.com/eliottcassidy2000/math/blob/345ed48dff4bb19af7fbb283ad417c75bc896694/research/weil-mixed-orbit-shared-commutator-center-depth.md): commutator support does not pay every other register; here vanishing sandwiches literally remove the quadratic tariff.
- [Euler's three-shore zero curvature language](https://github.com/eliottcassidy2000/math/blob/345ed48dff4bb19af7fbb283ad417c75bc896694/research/euler-gilbreath-three-shore-zero-curvature-language.md): separate legal cyclic transitions from their quotient; path shore 2 has two costs while leaves only one.
- [Moore57 local projector commutator spectrum](https://github.com/eliottcassidy2000/math/blob/345ed48dff4bb19af7fbb283ad417c75bc896694/research/moore57-local-projector-full-commutator-spectrum.md): commutator rank or spectrum is distinct from degree of conjugation, particularly in small characteristic.
This is a different cut from Fermat's digit-rotation local exponent staircase: the pair-specific interaction graph, before rounding exponents, can remove whole forbidden strips. Next question: when do actual W coefficients attain the new strips for sparse graphs?