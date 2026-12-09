# What powers of four actually complete: half rails, mixed trace, and the Moore seam

**PROVED.** The elliptic mixed line persists as exactly one hidden bit at every finite dyadic precision, detected by the top bit of the normalized trace. Diameter-two Moore graphs have an analogous, explicitly computable conductor seam: the pentagon has none at 2, while for every odd admissible degree the constant line and exactly the odd primitive eigenvalue glue modulo 2. The actual graph lattice has one and only one two-dimensional gluing block. Base four organizes these and several other exact readouts, but does not supply odd-prime data or prove the analytic signs.

Inputs: [elliptic overlap](absolute_gluing_first_dyadic_overlap_20261209.md), [six-edge tensor tower](absolute_radix_four_five_gluing_20261209.md), [Petersen quaternions and the incoming port](micro_macro_descent_atlas_20261205/PETERSEN-QUATERNIONS-AND-THE-INCOMING-PORT.md), [half-lattice triples](chanpak_49_443_half_lattice_angular_rails_20261203/README.md), [Moore four-state tiles](mixed_moore_four_state_tiles_20261127/README.md), [the edge-rooted Moore grid](moore_fixed_order_spectra_20261124/EDGE-ROOTED-GRID-AND-NATIVE-WINDOW.md), and [the quartic half-mesh](rh_quartic_mesh_nine_fourths_parity_20261208.md). In particular the assertion about degree 57 below is structural and conditional on existence, not an existence test.

## 1. Two parity legs and their half-lattice completion

Write \(H=\frac12\mathbb Z_{\ge0}\). In the address \(h=k/2\) the even indices give the integers and the odd indices the strict halves, with no other denominators. As an abstract Pythagorean model this split is literal on a finitely supported function \(f\) on \(H\):
\[
 \|f\|_2^2=\sum_{k\ \mathrm{even}}|f(k/2)|^2+
                  \sum_{k\ \mathrm{odd}}|f(k/2)|^2.
\]
It is not a claim that two positive integer leg lengths can have a strict half-integer hypotenuse. For actual half-lattice triangle lengths the inherited classification is sharper: if a lattice-primitive triangle has a strict half, both the hypotenuse and exactly one leg are strict halves; the other leg is an even integer. For odd coprime \(v>u>0\),
\[
 (a,b,c)=\left(\frac{uv}{2},\frac{v^2-u^2}{4},\frac{v^2+u^2}{4}\right),\qquad
 (c-b)(c+b)=a^2,\qquad c\pm b=\frac{(v,u)^2}{2}.
\]
Here the last notation means \(c+b=v^2/2,\ c-b=u^2/2\). Odd squares are \(1\bmod8\), hence the integer leg is even. This is the usual [Euclid parametrization](https://kconrad.math.uconn.edu/blurbs/ugradnumthy/pythagtriple.pdf) in the \(u=m-n,v=m+n\) chart. The base-four factors come from *squaring the half-unit*, not from changing the Euclid parameters.

The gluing calculation uses a different Pythagorean transformation on two marked diagonal entries \(a,d\):
\[
 (h,\ell)=((a+d)/2,(a-d)/2),\qquad
 a^2+d^2=2(h^2+\ell^2).
\]
Over the integers the image is the pair of sheets \(\mathbb Z^2\cup(\mathbb Z+\frac12)^2\): both integral if the original parities agree and both strict halves if the parities differ. The same expression over \(\mathbb Z_2\) measures the two cosets. Thus the comparison problem “do the two diagonal residues agree?” is exactly “does the midpoint stay on the integral rather than strict-half sheet?” Switching from the two marked endpoints to sum and difference creates a denominator which *only a seam condition* can remove. Once the midpoint is integral, computing it modulo \(2^n\) generally needs endpoint data modulo \(2^{n+1}\). The next result says exactly how much of that additional precision is really necessary.

## 2. One top bit, at every depth, on the elliptic comparison

Use the prior curve \(E:y^2=x^3-x\) over \(\mathbb F_3\), with \(\mathcal A=\mathbb Z_2[1,I,J,IJ]\), \(I^2=-1,\ J^2=-3,\ IJ=-JI\), and its two stable lattice classes \(R\subset O\) of index two. Write \(\mathcal B=\operatorname{End}(R)\cap\operatorname{End}(O)\) inside the common rational matrix algebra. The previous gluing calculation gives \(\mathcal A\subset\mathcal B\), index two, and equal residue diagonal entries on \(\mathcal A\) in a basis adapted to the common line. In particular \(\tau=\operatorname{tr}/2\) is integral on \(\mathcal A\), though not on all of \(\mathcal B\).

Let \(w=(J-1)(I-1)\). It acts by zero on both mod-2 endpoint lattices, so \(w/2\in\mathcal B\). But \(\tau(w)=1\), so \(w/2\notin\mathcal A\): it represents the unique other coset. For every \(n\ge1\),
\[
 \ker\!\left(\mathcal A/2^n\mathcal A\to
 \operatorname{End}(R/2^nR)\times\operatorname{End}(O/2^nO)\right)
   =2^n\mathcal B/2^n\mathcal A
   =\left\langle 2^{n-1}w\right\rangle\cong\mathbb F_2 .
\]
Indeed the condition is membership in \(2^n\mathcal B\), and \(2\mathcal B\subset\mathcal A\). The normalized trace sends the hidden generator to \(2^{n-1}\bmod2^n\); the endpoint ordinary trace had already determined the other \(n-1\) bits of \(\tau\). Therefore **two endpoints plus precisely one extra trace bit** recover the entire algebra element modulo \(2^n\). At modulus \(4^k\) the missing trace value is \(2\cdot4^{k-1}\), the high bit of the top base-four digit. This is one new bit per *view at depth k*, not k independent bits lost inside that view: all earlier such bits are already visible one binary level later. Neither the paired eigenvalue data nor either endpoint alone supplies this uniform economical reader.

More generally this argument applies to any integral algebra of index two inside the intersection of two endpoint orders and any integral linear comparison functional that takes a half-integral value on the missing coset. The full matrix-unit Boolean diagonal problem in the earlier note is a different experiment: the \(m\) independently variable diagonal entries really need \(m\) bits because arbitrary later products can isolate them.

## 3. The Moore identity gives a new, actual graph seam

Let \(A\) be adjacency of a diameter-two Moore graph of degree \(d\), \(N=d^2+1\) its order and \(J_N\) the all-ones matrix. Uniqueness of the marked length-two paths gives
\[
 A^2+A=(d-1)\,1+J_N .
\]
The constant eigenvalue is \(d\). On the sum-zero space the half-shift has exact norm identity
\[
  (A+\tfrac12)^2=(d-\tfrac34)1,\qquad
  \|(A+\tfrac12)x\|^2=(d-\tfrac34)\|x\|^2 .
\]
The two primitive eigenvalues are \((-1\pm\sqrt{4d-3})/2\); their midpoint \(-1/2\) really is the half-address of the comparison. This recovers the centered coordinate of the classical [Hoffman–Singleton argument](https://www.mathpuzzle.com/MAA/29-HoffmanSingleton/Venn%20Diagrams/ibmrd0405H.pdf). It is not a spectral proof of the existence of any new Moore graph.

* For \(C_5\) the two primitive roots live over the unramified quadratic extension of \(\mathbb Q_2\), since \(X^2+X-1\) has irreducible reduction. In that extension both primitive residues are distinct and neither equals the constant residue \(2\bmod2\). All three projectors are integral there. So there is no dyadic overlap debt in the pentagon after unramified coefficient splitting.
* For odd admissible \(d=3,7,57\) the roots are integers of opposite parity. Let \(\lambda\) be the odd root and \(\mu\) the even one. The even primitive projector \((A-d)(A-\lambda)/((\mu-d)(\mu-\lambda))\) is integral at 2. Since \((d-\lambda)(d-\mu)=N\) and \(v_2(N)=1\), \(v_2(d-\lambda)=1\). On the remaining constant and odd-primitive branches the **whole order** is the conductor fiber product \(\{(a,b)\in\mathbb Z_2^2:a=b\bmod2\}\). Indeed polynomial evaluation at \(d,\lambda\) has this image by linear interpolation, and the even factor splits off by the integral projector. The odd branch is \(1,-3,7\), respectively; the differences \(d-\lambda\) are \(2,10,50\).

The integral vertex lattice forces the same seam, not just an abstract polynomial model. Let \(L=\mathbb Z_2^N\), remove its even-primitive direct summand by the projector above, and let \(L_\lambda\) be the odd-primitive lattice. The remaining summand maps onto \(\mathbb Z_2\) by the sum of coordinates (the even projector has image of sum zero). Pick \(y\) of sum one there, and put \(z=Ny-\mathbf1\in L_\lambda\). It is primitive because its reduction in \(L/2L\) is the nonzero constant vector. Extend \(z\) to a basis of \(L_\lambda\). In the two-dimensional span of \(y,z\) the matrix of \(A\) is
\[
 \begin{pmatrix}d&0\\-(d-\lambda)/N&\lambda\end{pmatrix},
\]
and the other odd primitive basis vectors are honest scalar lines. The off-diagonal entry in the displayed block is a unit. Thus the full vertex lattice contains **one and only one mixed block**, not one for every primitive eigenvector; adjoining the separate integral constant and primitive eigensublattices has total index two. Over the residue field the mixed block has one nonzero nilpotent direction, while the two eigenline readings are just scalar.

On this block use \(\operatorname{tr}/2\). For a polynomial in A with eigenvalues \(a,b\) the normalized trace is the integral midpoint \((a+b)/2\). At every \(2^n\) the endpoint scalar readings miss exactly one class: \(2^{n-1}\) times the conductor generator supported on one branch with value 2, whose trace gives the same top bit as above. One can also take half the trace on the whole constant-plus-odd summand: the odd-primitive multiplicity is odd (reduce \(\operatorname{tr}A=0\) mod 2 and use the even root on the other summand), so its weight on the odd branch is a unit. This is a literal transfer of the trace-repair mechanism from the noncommutative elliptic order to a commutative graph comparison, not an identification of the two algebras.

There is no analogous claim that 2 is the only coefficient place. For instance at 5 the three degree-seven roots \(7,2,-3\) all coincide modulo 5, with all three pairwise differences divisible by 5 exactly once. The evaluation lattice of \(\mathbb Z_5[A]\) then has Smith exponents \((0,1,2)\). The hypothetical degree-57 roots \(57,7,-8\) have pairwise 5-adic orders \(2,1,1\), giving \((0,1,3)\). In each case the determinant is Vandermonde, one entry is 1, and the least valuation of a two-by-two minor is 1: all pairs of rows agree mod 5, and the constant/linear columns attain valuation 1 for an appropriate pair. The distinct odd-prime seam cannot be recovered merely by examining the dyadic one.

## 4. Which “powers of four suffice” statements transfer?

| Program | Exact reason powers of four suffice for the named readout | Retain what was not proved |
|---|---|---|
| All dyadic comparisons | The sequence \(4^k=2^{2k}\) is cofinal among dyadic moduli. This follows by reduction and uses compatible comparisons, not independent optimizations at different depths. | Does not recover odd-place integral information. At finite depth the extra trace bit above is necessary. |
| Four-vertex tournament six-edge normalization | Tensor cut projector has exact denominator \(4^k\) and explicit Smith channels, from the [radix-four edge tower](absolute_radix_four_five_gluing_20261209.md). Opposite-edge complementation has a different [three-bit integral clutch](../../01-canon/theorems/THM-2756-opposite-edge-projectors-parity-cancellation-and-integral-clutch.md). | Denominator/character alone is not the continuation data; these are different quotients of six marked edges. |
| Collatz block and inverse ternary tree | For \(T(n)=n/2\) or \((3n+1)/2\), the four inputs \(4k+r\) return \(k,\,3k+1,\,3k+2,\,9k+8\). At depth \(j\), mod \(4^j\) records exactly the ordered \(2j\)-bit parity word: length \(s\) fixes one residue mod \(2^s\), and its two lifts toggle next parity since their outputs differ by an odd power of 3. On a fixed inverse parity rail it is literally \(4^j\) in the formula \((2^{a_0}y4^j-1)/3\); \(v_3(4^d-1)=1+v_3(d)\) yields the ternary address isometry on that rail. | The two slope-3 packets have different carries. The single-rail inverse code does not identify the full Berggren and Collatz trees; no descent bound follows. |
| Chan–Pak physical repairs and AMM 12592 | The [physical radix-four repair](physical_radix_carry_20261116/README.md) has actual \(H=4P+1\to4P+3\to4(P+1)+1\). The [paired-bit port recurrence](chanpak_bott_cayley_periods_20261115/REFLECTION.md) has \(P'=4P+2tD-t^2\): one saved mixed term decides the carry. The AMM deterministic doubling map can be batched in pairs wherever it closes and the residual boundary record remains supported. | The physical cycle need not reopen at the new square; the AMM floor witness construction does not certify every epoch. A batching identity is not closure of the admissible family. |
| Local Euler/aliquot readouts | The [four-law valuation tower](simplex_tournament_mod18_20261205/FOUR-LAWS-FRACTAL-TOURNAMENT.md) has independent weighted base-four digits, retaining support, squarefreeness, total valuation and divisor count in one tree. For the [signed Ferrers split](reciprocity_ferrers_signed_aliquot_metagraph_20261209.md), odd-part mod 4 is enough for the dyadic sign once the 2-adic exponent is removed. | A dyadic sign is not the weight, odd-prime Euler factors, or the prime distribution. |
| Rule 30 and digit decoders | Two binary response letters make one ordered radix-four block. In [THM-4204's replay](rule30_debruijn_reset_thm4204.out) the actual reset begins at length four, and the dyadic products can be read on the cofinal even depths (powers of four). | Reset and equal counts are weaker than all relative responses. Block order matters; this yields no center-column nonperiodicity. |
| Prime-area and Pythagorean meshes | The [quartic half-mesh](rh_quartic_mesh_nine_fourths_parity_20261208.md) proves sufficiency of any one of \((j/2)^4,(2j)^4,(2j+1)^4\) and the equivalent odd-leg/even-leg/hypotenuse clocks in its specified RH criterion. Half length yields one-quarter square energy, and the consecutive quartic meshes give additive gaps \(O(X^{3/4})\). | **Fourth powers are not powers of four**: testing only \(4^k\) leaves gaps \(\asymp X\), and that interpolation proof does not transfer. The signs on the valid meshes are not proved here. |

In the elliptic and Moore calculations the repair is not “compute more scalar traces.” It is to identify the common integral order, then normalize the one trace that measures its midpoint. A compatible base-four tower is enough to retain all dyadic information and exactly one extra comparison bit in these examples. An absolute construction still has to produce its own geometric overlap and prove that the analogous finite-place and archimedean comparisons belong to the same object.
