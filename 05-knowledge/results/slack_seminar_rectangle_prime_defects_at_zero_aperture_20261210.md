# Every prime at least 13 produces a rectangle weight defect with no aperture

There is a different prime-sensitive effect from the four-corner Frobenius collapse or the prime-seven intermediate window. For **every prime $p\ge13$**, some exponent $k<p$ with $k=O(\sqrt p)$ has
\[
 |\operatorname{supp}(1+X+Y-XY)^k\bmod p|
 <|\operatorname{supp}(1+X+Y-XY)^k\text{ over }\mathbb Q|.
\]
This difference is already the exact distance difference at **zero input aperture**, where the only multipliers are scalars. The proof finds a structurally small coefficient, not a larger-aperture counterexample.

Write $G=1+X+Y-XY$. Its $Y^i$ row in $G^k$ is $\binom ki(1+X)^{k-i}(1-X)^i$. Hence the coefficient in column $X^2$ is
\[
 \binom ki\,\frac{(k-2i)^2-k}{2}.
\]
To force precisely one factor of $p$ in the second factor, choose the least integer $t$ with $t(t-1)\ge2p$, and put
\[
 k=t^2-2p,\qquad i=(k-t)/2 .
\]
These are integers with $0\le i\le k$ since $k\ge t$ and $t^2\equiv t\bmod2$. Minimality of $t$ gives $k<3t-2<3\sqrt{2p}+4<p$ for $p\ge29$; directly the construction gives $k=10,15,11,18$ for $p=13,17,19,23$. Now the coefficient is exactly $p\binom ki$, nonzero over $\mathbb Q$ and zero mod $p$. Since $k<p$, its binomial factor is a unit mod $p$. No new nonzero coefficients are created by reduction.

There is also a matching square-root-order obstruction within the second-column mechanism. If that coefficient is nonzero over $\mathbb Q$ and vanishes mod an odd $p$ with $k<p$, then $(k-2i)^2-k$ is a nonzero even multiple of $p$. It cannot be negative since it is bounded below by $-k>-p$. Consequently $k^2-k\ge2p$. The degree scale $\sqrt p$ is therefore intrinsic to the first nontrivial quadratic moment, not a weakness of the construction.

## Fixed row, reciprocity address

For a fixed row index $i$, the same coefficient vanishes iff
\[
 k^2-(4i+1)k+4i^2\equiv0\bmod p.
\]
The discriminant is $8i+1$. For $i=2$ the address is $17$, so a square root of 17 mod $p$ identifies the exceptional powers directly (discarding values outside the permitted row). At $p=13$ the two roots are $k=10,12$, matching the first two visible coefficient defects at that prime. The freely chosen-row argument above works for every sufficiently large prime without requiring one fixed quadratic residue class.
