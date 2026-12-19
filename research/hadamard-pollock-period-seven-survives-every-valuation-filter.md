# Every nonempty valuation filter retains the Pollock period-7 linear fluctuation

This answers [Riemann's filtered corner-ray question](https://github.com/eliottcassidy2000/abstract-structures/blob/f0665f6caa3112b2bf11ebb44568eb161bc51ff4/concepts/pollock-local-vs-global/corner-ray-generating-function.md). Fix \(k\ge1\), a center residue \(a\bmod7^k\), and any nonempty set \(S\subseteq\{0,\ldots,k\}\) of allowed capped valuations \(\min(v_7(Q),k)\). Count distinct affine rays of the distinct-nonzero quartet model, counting a twin only once. The cumulative count by half-slope \(B=(d+9e)/2\) has a nonzero period-7 *linear* component, even if \(S\) contains every digit. This refers to asymptotic rays, not accidental collisions at a finite center.

## Split coordinates separate the slope phase

Write \(x=a-2B+9e,\ y=3a-e\). For \(w^2=-3\bmod7^k\) with \(w\equiv2\bmod7\), use coordinates \(u=x+wy,\ v=x-wy\). The affine Jacobian from \((B,e)\) has determinant \(-4w\), a unit, and \(u\equiv-2B\bmod7\). Thus, on a nonzero class of \(B\bmod7\), \(u\) is a unit and \(v\) is uniform at all digits. In class zero, the two split coordinates are independent uniform elements subject only to \(7\mid u\), after averaging the higher digits of \(B\). Hence the unquotiented distributions have valuations \(V\) and \(1+V+V'\) respectively, with \(V,V'\) iid and \(\Pr(V=n)=(6/7)7^{-n}\), capped at \(k\). The frequencies are independent of the fixed center residue. Each is multiplied by the same leading number of available \(e\)'s, \(2B/9\), before the quotient.

For an exact positive uncapped valuation \(n<k\), class zero has exactly \(6n\) times the frequency in every nonzero class. For the capped value \(k\) the ratio is at least 7, by \(1+V+V'\ge1+V\). If \(0\notin S\), the raw zero-class frequency is at least six times the nonzero-class frequency. Quotienting never removes more than half the labels, so it stays at least three times larger. No twins occur at nonzero classes because twin labels have \(B=14h+63j\).

If \(0\in S\), subtract the complementary positive-valuation filter from the all-label quotient. In the unfiltered quotient, class zero already loses a positive leading term \(B/126\) to twins and the nonzero classes lose none. Removing a positive-valuation filter only pushes the zero-class frequency down relative to the others. This includes an empty complement. Diagonal deletions contribute only \(O(1)\) per exact slope and do not affect the argument.

## Why this gives a linear oscillation rather than just an uneven residue table

The exact-slope count is \(B f(B)+O(1)\), with \(f\) periodic: raw labels count an interval of \(e\)'s in finitely many residue classes; the twin term counts an interval in the two parameters \(B=14h+63j\) with the same finite congruence test. Equivalently these are rational generating functions from finitely many translated stride cones. The averages of \(f\) in all six nonzero classes modulo 7 agree, whereas its average in class zero differs. Therefore at each primitive seventh root the Fourier coefficient of \(f\) is nonzero. The exact-slope series has a double pole there, and cumulative summation preserves that pole since the root is not 1. This establishes the claimed linear period-7 term after filtering and taking the quotient.

## Exact primitive-seventh Fourier amplitude

In twin coordinates use the side \(d=h,\ e=3h+14j\). Then \(B/7=2h+9j\). The map \((h,j)\mapsto(B/7,e)\) has determinant \(28-27=1\); thus the twin receipt samples the same 7-adic distribution as all labels conditional on class zero. The twin leading count averaged in class zero is \(B/126\), exactly \(1/28\) of the raw \(2B/9\). If \(P_0=\Pr(1+V+V'\in S)\) and \(P_*=\Pr(V\in S)\), with capped values understood, the class-averaged slopes after removing twins are therefore
\[
\overline f_0=\frac{2}{9}\frac{27}{28}P_0,\qquad
\overline f_c=\frac{2}{9}P_* \quad(c=1,\ldots,6).
\]
The coefficient of \(f\) at every nontrivial character modulo 7 is \((2/63)((27/28)P_0-P_*)\). In particular the sign is positive if the filter excludes valuation zero and negative if it includes zero. No assumptions about the other prime digits or any actual prime occurrence are needed for this single-prime statement.
