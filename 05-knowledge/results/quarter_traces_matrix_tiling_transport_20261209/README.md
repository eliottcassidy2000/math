# Quarter traces, two Collatz slopes, and the 9/4 transfer

Uses the two period-three traces of x↦x²−29/16 from the [older quadratic dynamics work](../collatz_mod6_20260917_zsigmondy_triad.md) and the shifted tripling in [THM-4568](../../../01-canon/theorems/THM-4568-the-nine-fourths-growth-lemma-is-exactly-sharp.md). These are two distinct uses of the same affine map, not a transfer of matrix multiplication bounds to dynamics.

## The exact two-trace algebra

For f_c(x)=x²+c the period-three traces satisfy s²+s+c+2=0. One direct verification is the exact factorization of (f_c³(X)−X)/(f_c(X)−X) into the two cubics
\[
 G_s(X)=X^3-sX^2+(c-s-1)X-\big(c(s+1)+1\big)
\]
for the two roots s and −1−s. Substitution also gives G_s(f_c(X))≡0 mod G_s(X). For the nonparabolic real parameters used below the cubics are distinct, have simple roots (discriminant (4s²+6s+9)²), and no fixed root, since a fixed point in the exact-three factor requires a primitive cube-root multiplier (that gives a nonreal c). Thus these are actual two 3-cycle traces, not just a formal quadratic.

At c=−29/16 the values are s=−3/4,−1/4. With Y=4X the two cubics become
\[
 Y^3+3Y^2-33Y-35=(Y+7)(Y-5)(Y+1),
 \qquad Y^3+Y^2-41Y+23.
\]
The latter has no rational root: the only possible integer roots are ±1,±23. So the trace labels are both rational while only one cycle splits into rational points. The marked integral trace order is itself a conductor: with t=4s its relation is (t+3)(t+1)=0, and
\[
 \mathbb Z[t]/((t+3)(t+1))\simeq\{(u,v)\in\mathbb Z^2:u\equiv v\bmod2\}.
\]
Modulo 2 the two labels coincide; separating them needs the next digit (or the two idempotents after inverting 2).

## Why 9/4 appears in an actual product

Read a trace s by the operator
\[
 M_s=\begin{pmatrix}-2s&-s-1/4\\0&1\end{pmatrix}.
\]
The s=−3/4 sheet is the odd shortcut O(x)=(3x+1)/2 and the s=−1/4 sheet is the even shortcut E(x)=x/2. As affine maps these formulas are exact; physical Collatz use also requires the parity guards. Swapping trace sheets exchanges the two slopes 3/2 and 1/2. Consequently the four ordered two-step products have slopes 9/4,3/4,3/4,1/4. In particular O²(x)=9x/4+5/4 holds on the actual two-odd guard x≡−1 mod4. The two mixed products have the same slope **and different carries**:
\[
 O\circ E=3x/4+1/2,\qquad E\circ O=3x/4+1/4.
\]
This is an exact matrix calculation of what the unmarked slope loses. In normalized integer matrices 2M_s the missing carries differ by one in the upper-right cell of the product, then division by 4 restores the quarter.

The older 9/4 tensor profile instead obtains a 4/3 growth threshold and hence uses 3·(3/4)=9/4. Its shifted tripling at profile parameter a=2 is exactly h↦3h+1. The shared affine center and the exact product above give a bridge between the formulas; they do not replace the rank/concavity proof or imply a bound on the matrix multiplication exponent from Collatz.

## Putting the old tripler on both trace sheets gives a new arithmetic test

The trace involution s↦−s−1 and h↦3h+1 have the same center −1/2. Use that same tripler on both sheets:
\[
 s_r^\pm=-\tfrac12\pm\tfrac{3^r}4,\qquad
 c_r=-\tfrac74-\tfrac{9^r}{16}\quad (r\ge0).
\]
These are the two period-three traces for f_(c_r). The coefficient change is the square of the actual ternary gap growth: c_(r+1)+7/4=9(c_r+7/4). But **neither sheet admits any rational 3-cycle once r≥1**. In fact there are no Q_3 points of any odd period. For r≥1, c_r≡−1 mod3 and any 3-adic periodic point is integral (negative valuation doubles under x²+c_r). Modulo 3 the map x²−1 has only the cycle 0↔2, with 1 feeding in. Reduction of any odd period would have to land on an odd cycle, impossible. At r=0 the three known rational points survive that test and the first cubic actually splits.

This is a concrete instance where carrying the same centered tripling to an arithmetic sheet *creates a definite local obstruction*, even though the two rational trace values continue to exist at every rung.
