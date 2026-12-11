# Correlated prime locks can require any threshold of completed reads

Weil's paired lock can be made to require \(t\) coordinates at a
time, with every smaller partial read giving zero information.
Fix an odd \(p\), \(2\le t\le m\le p\), and depths \(u_j\to\infty\).
At each depth use \(m\) distinct prime-clock coordinates with
orders at least \(p^{u_j}\) in their principal transport parts;
reduce the marked exponent of each to \(R_j=\mathbb Z/p^{u_j}\).
Use distinct addresses from \(\mathbb F_p^\times\cup\{\infty\}\),
lifting finite addresses to integer representatives.

Choose \(s\ge1\). At each block require that the observed vector
\(x_i\in R_j\), after multiplication by the unit
\(f_0(a_i)\) for \(f_0(X)=p^s+X^{t-1}\), be the evaluation vector
of a polynomial of degree at most \(t-1\) whose constant term
is \(w\bmod p^{u_j}\) for a **single** \(w\in\mathbb Z_p\).
At \(\infty\) use its coefficient of \(X^{t-1}\).
This defines a closed subgroup containing the all-ones transport
\(\delta\), with \(w(\delta)=p^s\).
The kernel of \(w\) is a product of finite block kernels,
including all the extra input digits lost in reductions.

Any \(t\) coordinates in a block determine its whole polynomial:
the Vandermonde determinant is a unit, including the version
with one leading-coefficient row at infinity. Fewer than \(t\)
coordinates remain arbitrary for each fixed \(w\).
Indeed if infinity is observed, fix the highest coefficient
first; the remaining equations in coefficients of \(X,X^2,\ldots\)
are a Vandermonde system times the nonzero addresses.
If it is not observed the same lower-power system has enough
columns immediately. Thus for a finite bank, the precision in
\(w\) is exactly the largest \(u_j\) with at least \(t\) reads
in a single block. Several incomplete blocks do not add precision.

As in the paired model, every continuous additive character kills
the dense torsion of the kernel and therefore factors through
\(w\); the ideal of its possible values on \(\delta\) is
\(p^s\mathbb Z_p\). An additive \(\mathbb Z_p\)-valued character taking value
\(\log b_{\rm principal}\) at \(\delta\), \(b=-2\), exists iff
\(s\le v_p(b^{p-1}-1)\). To pass from the additive to the unit target use
the \(p\)-adic logarithm and exponentiate the character
coefficient \(\log b_{\rm principal}/p^s\) only when it lies in
\(p\mathbb Z_p\). **Accordingly the exact condition for a
\(\mathbb Z_p^\times\)-valued character is
\(s< v_p(b^{p-1}-1)\)**; equality instead supplies a character
valued in the standard logarithmic target \(\mathbb Z_p\),
but not a principal-unit-valued character. The exponent read
budget itself is unaffected by this choice of target.
