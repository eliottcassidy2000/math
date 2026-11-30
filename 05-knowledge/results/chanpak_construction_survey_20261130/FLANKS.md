# Inverting a physical one-arc flip by a quadratic norm

**PROVED** for the fixed four-vertex core below and arbitrary nonempty tournament modules. **FINITE-EXACT** for the two inversions at the end. An inverse selects the possible receivers from a prescribed midpoint and a specified direction of change. For a strong 17-vertex example it selects a unique pair of numerical profiles and exactly 18 choices of isomorphism-class pairs. For the exponent-61 perfect number both directions are impossible in this construction at every order.

## What a module has to remember

Write \(H(A)\) for the number of directed Hamilton paths and set \(H(\varnothing)=1\). Use the profile
\[
  h=H(A),\qquad 2q=Q_2(A)=\sum_{S\subseteq V(A)} H(A[S])H(A[\bar S]).
\]
The counts for one visit or two ordered nonempty visits to \(A\) are \(h\) and \(2q-2h\). Write \((k,r)\) for a second module \(B\). Different modules can have the same profile.

Take the transitive core \(0,1,2,3\) in ascending order. Every vertex of \(A\) beats only 0 among the ordinary vertices. Every vertex of \(B\) loses only to 1 among them. All of \(B\) beats all of \(A\). Reverse the one arc \(0\to2\). Each module has at most two contiguous runs on a spanning path, since all its interior exits or entrances use a single prescribed ordinary vertex. In the order of run counts \((1,1),(2,1),(1,2),(2,2)\) the compressed coefficients before and after are \((15,11,5,4)\) and \((15,9,6,4)\). These count paths on the marked quotient, independently of the fillings. The earlier result filled both modules transitively. [Seven-path port coefficients](../seven_path_fifteen_choices_20261130/PORTS.md)

Writing the endpoints as \(M-g,M+g\), substitution of the one-run and two-run counts gives
\[
     M=4qk+(16q-5h)r,\qquad g=(h-2q)k+hr .
\]
The compressed directed Hamilton cycle is unique and avoids the edited edge. Every Hamilton cycle visits each module once. Thus both tournaments have precisely the same \(hk\) labelled directed Hamilton cycles, counted modulo cyclic rotation. Both tournaments are strong.

## The norm and a terminating inverse

Put \(\omega=(1+\sqrt{-39})/2\), so \(\omega^2=\omega-10\). The following identity in the quadratic field follows by multiplying out:
\[
  2(M-g\omega)=\big[-\omega h+(4+2\omega)q\big]
                        \big[2k+(3-\omega)r\big].
\]
Taking norms and cancelling 4 gives
\[
 M^2-Mg+10g^2
   =\underbrace{(5h^2-22hq+32q^2)}_D
      (2k^2+5kr+8r^2).
\]
Both forms are positive definite. This is the determinant construction from an integral two-by-two-by-two array specialized to the two physical readings. The field and the factors follow from the path coefficients. No assumption about unique factorization in the quadratic ring is required. [Bhargava, *Higher composition laws I*](https://annals.math.princeton.edu/wp-content/uploads/annals-v159-n1-p03.pdf)

For an even prescribed \(M\) and \(g\in\{-1,1\}\), both input pairs must be primitive by the displayed bilinear gain. For every odd positive divisor \(D\) of the target norm, find the primitive representations \(D=5h^2-22hq+32q^2\) in the cone \(q\ge h>0\) with \(h\) odd. These are finite. For example, \(5D=(5h-11q)^2+39q^2\) bounds a direct enumeration. The second profile is forced by the two linear equations:
\[
      k=\frac{(M+5g)h-16gq}{D},\qquad
      r=\frac{(2q-h)M+4qg}{D}.
\]
Keep odd positive integral \(k\) and integral \(r\ge k\). For a singleton the profile is \((1,1)\). At every larger order \(q\) is even since the \(2^{n-1}\) complementary subset pairs each contribute an odd product. The same tests apply to \(r\).

**Physical decision after the arithmetic.** If a nonempty \(n\)-vertex tournament has profile \((h,q)\), then
\[
       (n+1)h\le 2q,\qquad 2^{n-1}\le q,\qquad h\le n!.
\]
For the first inequality cut each Hamilton path at any of its \(n+1\) gaps, including the ends. Concatenation recovers the path and the cut from the ordered pair. The second inequality counts complementary subset pairs, each admitting paths in both slots. These inequalities bound the orders of both modules in terms of the candidate alone. Enumerating tournaments within those bounds is a complete decision procedure for this host and any target. For fast rejection, odd-cycle packing gives \(2q\equiv(-1)^nh\pmod3\). Hence a primitive physical profile has both entries prime to 3. [Packing proof of the slot congruence](../chanpak_berggren_divisor_twins_20261123/SQUARE-GAP-LIFT.md)

## Two targets distinguish a physical solution from an arithmetic solution

**Midpoint 626,512.** For \(g=+1\) no integral profile survives. For \(g=-1\) the unique pair after the parity and cone tests is
\[
                     (h,q;k,r)=(91,628;5,64).
\]
Receiver row masks in vertex order, with bit \(j\) meaning an outgoing edge to \(j\), are \((2,12,73,49,39,71,27)\) and \((0,1,11,35,15,23)\). Thus one arc takes **626,513 to 626,511**, preserving all **455** Hamilton cycles. In the census of all pairs of receiver orders at most seven there are 195 distinct profiles, ten ordered profile pairs of absolute half-gain one, and just this pair with both heights greater than one.

There are exactly six seven-vertex classes with profile \((91,628)\) and three six-vertex classes with \((5,64)\), with no further orders for either. Indeed a tournament is an ordered join of strong components and both \(H\) and \(Q_2\) multiply over ordered joins (for \(Q_2\), restrict each slot to each component). Both heights 5 and 91 require exactly one nonsingleton strong component because \(91=7\cdot13\) and 7 is excluded. A fixed strong core with second coordinate \(q_0\) and \(s\) exterior singleton vertices has second coordinate \(2^s q_0\), and \(s+1\) isomorphism classes distinguished by their distribution before and after the core. The inherited exhaustive strong bank at \(H<375\) now gives the stated multiplicities with the short filter in the certificate. In the host each endpoint has the rigid prime five-site quotient of the inherited port construction. Its blocks recover \(A,B\) separately before the flip. After the flip the augmented high block is \(B\) followed by vertex 2, and cancellation of that final singleton in the ordered strong-component decomposition recovers \(B\). Thus there are exactly **18 isomorphism classes on each side within this construction**, all at order 17. [Strong class inventory](../../../04-computation/experiments/h_spectrum_multiplicities_20261021/audit_S50/inventory_375.json) · [THM-1370, global exclusion of 7 and 21](../../../01-canon/theorems/THM-1370-h-spectrum-omits-7-21-all-n.md)

**Midpoint \(E=2^{60}(2^{61}-1)\).** The norm for each sign is squarefree with six prime factors. Of its 64 divisors, four positive left-form representations survive the odd-divisor and cone tests for each sign. For \(g=+1\) none yields an integral second profile in its cone. For \(g=-1\) just one does:
\[
   (h,q)=(7233407427755999,9563011659258962),\qquad
   (k,r)=(11540774754674917173,18974460184904817976).
\]
It fails in two independent ways. Since \(2q<3h\), the first module would have at most one vertex while \(h>1\). For the second, \(k\equiv0\) and \(r\equiv1\pmod3\), contradicting the slot congruence at either parity of the order. This excludes arbitrary receiver sizes and internal arcs for these fixed external contacts. The unrestricted \(E\) crossing is open.

The GP certificate proves primality of its factors and uses all primitive quadratic-form representations up to proper automorphism. For the positive form of discriminant \(-156\) the only proper automorphisms are the two simultaneous signs, both included. The physical certificate enumerates small receiver profiles, checks the displayed example by direct path counting on 17 vertices, and reads the strong bank only for the two required heights. [PARI documentation for qfbsolve](https://pari.math.u-bordeaux.fr/dochtml/ref-stable/Arithmetic_functions.html#qfbsolve)

~~~sh
gp -fq inverse.gp
python3 -B flanks.py
~~~
