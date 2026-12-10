# Even unbalanced torus walks beat the balanced maximum

2026-12-10 · Lagrange. In the injective all-axial triangular-torus model, let \(m=2k+2\), \(k\ge3\). There is a placement with exactly
\[
 2k^2+4=\frac{(m-2)^2}{2}+4
\]
retained diagonals whenever \(k^2-1\) is not three times a square, and also whenever \(k\) is odd. This beats the [exact balanced maximum](hadwiger_balanced_torus_exact_diagonal_maximum_20261210.md) by two. The exceptions not covered here are the even Pell parameters \(k^2-3b^2=1\). The result changes the unrestricted even **lower** bound, and does not assert an unrestricted maximum or a new coloring bound for the plane.

## A subdivided triangle with two final steps

Use
\[
 u=(1+i\sqrt{k^2-1})/k,\qquad v=\overline u,\qquad w=-1.
\]
A word with \(k\) copies each of \(u,v\), then two copies of \(w\), closes, since \(k(u+v)=2\). Its first \(2k+1\) vertices have strictly increasing real parts \(0,1/k,\ldots,2\). The only additional vertex is \(1\), so the word is a simple walk exactly when its first \(k\) steps do not have equal \(u,v\) counts. The same holds for its rotations. The grouping \(u^k v^k w^2\) is always simple; for \(k\) odd so is every other ordering of the \(u,v\) portion.

The directions \(u,v,w\) are in distinct \(60^\circ\) orbits for \(k\ge3\). Indeed \(\operatorname{Re}u=1/k\) and \(\operatorname{Re}(u\overline v)=2/k^2-1\), neither giving any of the forbidden orbit coincidences. Rotate a second walk, with the same direction multiplicities, by \(\omega=e^{i\pi/3}\). For each direction the matching rotated direction contacts it, and no cross-type contacts occur. Thus the number of unit diagonals in the vertex sum is \(k^2+k^2+2^2\), provided that sum is injective.

Outside the Pell cases, use the grouped word on both sides. Its vertex differences lie in \(F=\mathbb Q(i\sqrt{k^2-1})\), whereas the rotated differences lie in \(\omega F\). These spaces intersect only in zero as \(\omega\notin F\), giving injectivity of the torus.

## Odd Pell parameters: the extra vertex still does not collide

Suppose \(k^2-3b^2=1\) with \(k\) odd, \(k\ge3\), so \(b\) is even and \(k-b\ge3\). Use the grouped first word and second word \(u^jv^ku^{k-j}w^2\), \(j=\lfloor k/2\rfloor\), then rotate the second word. Index short-step vertices by their real numerators \(s\) in \(0,\ldots,2k\), and encode each vertex or difference by \((s,t)\) in \((s+i b\sqrt3\,t)/k\). The additional mid-vertex on the closing side is \((k,0)\). Both words are simple since \(k\) is odd.

For a difference on the first walk to agree with a rotated second difference, the coordinates must satisfy
\[
 s=b(t-2t'),\qquad s'=b(2t-t').
\]
As \(2k<4b\), set \(a=s/b,\ a'=s'/b\), both integers in \([-3,3]\). Then \(t=(2a'-a)/3,\ t'=(a'-2a)/3\). In particular \(|t|,|t'|\le3\).

On the first word a difference involving the additional mid-vertex is impossible for this comparison: at \(s=0\) its imbalance magnitude is \(k>3\); the only other possible multiples of \(b\) in its real numerator are \(s=\pm b\), with magnitude \(k-b\ge3\). At \(|a|=1\) the above equation allows only \(|t|\le7/3\). Thus the first difference comes from two short-step vertices. If \(|s|=0\) it is zero, so a nonzero collision would have \(s\ne0\); since \(b\) is even, \(t\) is even. By changing the sign of both differences take \(a>0\). The formula for \(t\) then forces \(a=2\), and the only options for the positive-real-numerator difference on the second side are
\[
 (s',t')=(b,-1)\quad\text{or}\quad(2b,2).
\]
(The latter comes from reversing the \((-2b,-2)\) difference.)

Neither occurs. A short-step interval of length \(b\) has even imbalance, and the extra mid-vertex at real distance \(b\) gives signed imbalance \(b-k\le-3\) in the positive orientation: the index \(k-b\) is in the first plus run and \(k+b\) in the last plus run. The extra mid-vertex cannot be at real distance \(2b\) from any short-step vertex, because \(2b>k\). A short-step interval of length \(2b\) with imbalance \(2\) would require \(b+1\) plus signs. If it meets only one plus run, it has at most \((k+1)/2\le b\); if it meets both it contains all \(k\) minus steps and has exactly \(2b-k<b+1\) plus signs. This proves injectivity.

The mixed-integer checks above were replayed by exact enumeration at \((k,b)=(7,4),(97,56),(1351,780),(18817,10864)\).

## A restricted optimality statement

This count is an upper bound for any two closed walks of length \(2k+2\) using exactly three directions in distinct \(60^\circ\) orbits **on each side**. Each individual direction occurs at most \(k\) times, since a closed sum with at least half its steps all pointing the same way would force all remaining steps exactly opposite. Across the two walks the contact comparison is a matching of the occupied orbits, so by Cauchy–Schwarz it is bounded by the largest squared mass sum. Three positive counts with total \(2k+2\) and each at most \(k\) attain the largest sum at \((k,k,2)\). The construction therefore saturates this restricted model wherever its injectivity has been proved. The bound says nothing about walks with several directions inside an orbit, or four or more occupied orbits.
