# Unequal triangle-seam cospectrality requires a genuinely irregular child

[Hadamard's twelve-vertex minimum](https://github.com/eliottcassidy2000/math/commit/49c6e95aafea4023f1141fbf1610ced257e503ae) allows arbitrary children. A different obstruction holds at every size: **no distinct-size triangle seam with all three children regular is Laplacian cospectral with its reversal**. There is a quantitative degree-deficit test for nonregular children as well.

Let the sizes be \(a<b<c\) and use the direction in which the middle child beats the largest. The quotient spectra already agree. After removing the matching quotient factors, the remaining internal Laplacian roots are shifted by the sizes of the beaten children. For a child of order \(n>1\), the mean real part of these \(n-1\) roots is exactly \(n/2\), since the trace is \(n(n-1)/2\). Every real part is at most \(d_{\max}+1/2=n/2+\Delta\), with \(\Delta=d_{\max}-(n-1)/2\). To see this for a nonregular child, compress the Laplacian to the orthogonal complement of constants. Constants form an invariant kernel, so the compression has just the internal roots including any additional zeros. Its Hermitian part is the compression of \(\operatorname{diag}(d)+(I-J)/2\); on the complement this has maximum at most \(d_{\max}+1/2\).

In the forward orientation some root of the middle child has real part at least \(b/2+c\). In reverse the three classes of internal roots have real-part bounds
\[
 a/2+c+\Delta_A,\qquad b/2+a+\Delta_B,\qquad c/2+b+\Delta_C.
\]
Ignore a class if its child is a singleton. Therefore cospectrality requires at least one of the following (for a nonsingleton child):
\[
 \Delta_A\ge(b-a)/2,\qquad
 \Delta_B\ge c-a,\qquad
 \Delta_C\ge(c-b)/2 .
\]
All three fail for regular children. This is a one-sided maximum-score condition, requiring no enumeration of internal packets or complex eigenvalues. It does not assert that meeting any of the bounds is sufficient.
