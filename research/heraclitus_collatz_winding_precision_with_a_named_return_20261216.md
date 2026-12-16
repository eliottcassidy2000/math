# A named return can restore the missing ternary seed precision

Use the [omitted-boundary winding family](https://github.com/eliottcassidy2000/math/blob/2b167fdb8c7fd7f22dee551d357ad09c84cf87b2/research/collatz-missing-odd-boundary-winding-tariff.md). Two odd hops have fixed total duration \(K\), fixed low hop residues modulo \(P=2\cdot3^{E-1}\), and variable split \(j\) of the extra periods. The two-hop map is \(y=A x+c_j\), with \(v_3(A)=2\) and \(v_3(c_j-c_{j'})=E+v_3(j-j')\). We do not read the midpoint.

Add one genuinely relational mark: after a **named common suffix** \(G(y)=D y+F\), record the return displacement \(x-G(y)\bmod3^R\) (zero is the ordinary return). Let the usual input and two-hop terminal receipts have precisions \(3^S,3^B\), respectively, and \(g=v_3(D)\), the number of odd steps in the suffix. Precision zero means no read. Set
\[
T=\max\!\left(
       \min\bigl(B,\max(S,R)+2\bigr),\quad
       \min(S,R)-g
      \right).
\]
For any nonempty received transcript, the allowed winding placements are **exactly one class modulo \(3^{\max(0,T-E)}\)** within the allowed range. This does not require the return to be zero, only that the recorded displacement be known. It distinguishes a comparison to the input from another read of the transported output.

## Proof and difference system

Assume one history realizes the transcript. Compare another winding to it, writing \(\Delta x,\Delta y,c=\Delta c_j\). All variables live in the 3-adic residue rings since all dyadic denominators are units. The three receipts say
\[
 \Delta x\equiv0\bmod3^S,\qquad
 \Delta y\equiv0\bmod3^B,\qquad
 \Delta x-D\Delta y\equiv0\bmod3^R .
\]
Since \(\Delta y=A\Delta x+c\), substitute \(\Delta x=(\Delta y-c)/A\). Equivalently, \(\Delta y\) must satisfy
\[
 \Delta y\equiv c\bmod3^{S+2},\quad
 \Delta y\equiv0\bmod3^B,\quad
 \Delta y\equiv c/(1-AD)\bmod3^{R+2}.
\]
The first congruence ensures the division by \(A\) is integral at 3, and \(1-AD\) is a unit. Three congruences of powers of one prime are compatible iff the three pairs agree at the smaller precision. The first and second require \(v_3(c)\ge\min(S+2,B)\); the second and third require \(v_3(c)\ge\min(B,R+2)\). The first and third require \(v_3(c)+2+g\ge\min(S+2,R+2)\), since the difference of their right sides is a unit times \(ADc\). Taking the maximum gives exactly \(T\).

Sufficiency is about actual finite paths as well as residue systems. Once the required input 3-adic class has been chosen, use CRT with the unique dyadic cylinder for the named two-hop itinerary followed by the common suffix, with terminal oddness where specified. Pick an arbitrarily large positive representative. This produces every compatible placement on either signed rail, without asserting both placements can occur on one fixed initial seed. Exhaustive small residue enumeration over 900 precision/suffix-depth combinations checked this difference system and all of its possible \(c\) classes.

## Two useful limits

- With no actual return information (\(R=0\)), the formula is exactly the earlier \(\min(B,S+2)\) cap on carry precision. With a sufficiently deep return, \(R\ge B\), all \(B\) endpoint trits can be used even when \(S\) is small. In particular \(S=E,\ B=R=E+5\) recovers the winding modulo \(3^5\), not just modulo 9.
- With no \(y\)-receipt (\(B=0\)), the input and return alone still use \(\max(0,\min(S,R)-g)\) carry trits. A suffix with \(g\) odd steps hides exactly those first \(g\) trits. With neither \(x\) nor \(y\) marked, a return alone does not distinguish the winding; different finite seeds absorb it.

This is a sharp readout in a named finite family. A nonperiodic orbit is not known to supply the high-precision return that the successful case requires.
