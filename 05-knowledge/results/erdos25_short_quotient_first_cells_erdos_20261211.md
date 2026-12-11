# Erdős #25: only the first quotient cell can create a density defect

**PROVED, restricted criterion.** For arbitrary residues and increasing distinct moduli, every point beyond its first owner’s first quotient period contributes the predicted Haar density, in both the natural and logarithmic averages. The exceptional part has an exact first-cell formula. One can also use shorter periodic *supersets* of the owner sieves: if their reciprocal-weighted widths are summable and their periods are \(O(\log m)\), the activated union has logarithmic density equal to Haar. This does not settle [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25).

## 1. Setup and a uniform late-cell bound

Use \(0\le a_m<m\) and write \(C_m=\{n:n\equiv a_m\bmod m\}\). Positive activated hits from \(m\) are exactly \(n=a_m+mk\) with \(k\ge1\). A hit has first owner \(m\) precisely when its quotient belongs to
\[
 F_m=\{k:a_m+mk\notin C_j\text{ for every earlier modulus }j<m\}.
\]
Indeed an earlier class that matches \(n\) is already active, since \(n\ge m>j\). Thus \(F_m\) is exactly periodic with some finite period \(Q_m\). The mass of the cylinder \(C_m\setminus\bigcup_{j<m}C_j\) in the profinite integers is \(d(F_m)/m\), where \(d\) is the fraction of quotient residues. Hence \(\beta=\sum_m d(F_m)/m\le1\) is the Haar measure of the full unactivated union. This is the first-kill quotient of [Chojecki, Proposition 4.2](https://www.ulam.ai/research/erdos25.pdf).

Consider a periodic guard \(G_m\supseteq F_m\) of period \(q_m\), with \(S_m=G_m\cap[1,q_m]\), width \(w_m=|S_m|/q_m\), and first-cell charge \(\ell_m=\sum_{r\in S_m}1/r\). It need not be defined by a subset of earlier rules. For \(t\ge1\), restrict to \(q_m<k\le t\) and \(k\in G_m\). The cell \((bq_m,(b+1)q_m]\) with \(b\ge1\) has at most \(|S_m|\) selected points, each with \(1/(a_m+mk)\le1/(mbq_m)\). Consequently the count and harmonic sum in the late cells satisfy
\[
 N_m^{\rm late}(t)\le w_m t,\qquad
 H_m^{\rm late}(t)\le (w_m/m)(1+\log t).
\]
Both are zero for \(t<q_m+1\), and the first cell’s full harmonic sum is at most \(\ell_m/m\). No relative equidistribution at a short cutoff has been assumed.

## 2. Exact defect identity and sharp-period sufficient test

Let \(U\) be the activated union. For each \(m\) choose any exact period \(Q_m\) of \(F_m\), and put \(Z=\{n\in U:k(n)\le Q_{m(n)}\}\), where \(m(n)\) is the actual first owner. With \(H_E(X)=\sum_{n\le X,n\in E}1/n\), one has
\[
 \frac{|U\cap[1,X]|}{X}
   =\beta+\frac{|Z\cap[1,X]|}{X}+o(1),\qquad
 \frac{H_U(X)}{\log X}
   =\beta+\frac{H_Z(X)}{\log X}+o(1).
\]
For each fixed \(m\), the late count and harmonic average converge to \(d(F_m)/m\): deleting a finite first cell does not affect either mean of the corresponding progression union. For the sum over \(m\), use the late bounds at \(t=(X-a_m)/m\) and the summable majorant \(d(F_m)/m\) for the count, and \(O(d(F_m)/m)\) for the harmonic average when \(X\ge2\). Sum only actual first owners, so there is no overlap. In particular, existence of the survivor’s logarithmic density is equivalent to existence of the logarithmic density of \(Z\); equality to \(1-\beta\) is equivalent to \(H_Z(X)=o(\log X)\).

For arbitrary supersets \(G_m\), suppose
\[
 \sum_m \frac{w_m}{m}<\infty,\qquad
 \sum_m \frac{\ell_m}{m\log(2m)}<\infty. \tag{1}
\]
For \(m>M\) the late contribution is at most \((1+\log X)\sum_{m>M}w_m/m\). A first-cell contribution only occurs for \(m\le X\). The normalized sum of *all* first cells tends to zero by dominated convergence: the \(m\)-th term is at most \(\ell_m/(m\log X)\) if \(m\le X\), dominated for \(X\ge2\) by \(2\ell_m/(m\log(2m))\), and for fixed \(m\) it tends to zero. The finite owner prefix has logarithmic density \(\sum_{m\le M}d(F_m)/m\). Sending \(M\to\infty\) proves that \(U\) has logarithmic density \(\beta\) and the survivor has \(1-\beta\).

In particular **\(q_m\le C\log(2m)\)** makes the second condition automatic from the first, since \(\ell_m\le q_m w_m\). This avoids the loss from estimating an entire near-horizon window by an unconditional reciprocal count. When \(G_m=F_m\), only the period condition needs checking. Even for superlogarithmic periods, the more precise bound \(\ell_m\le H_{|S_m|}\) or the actual positions in \(S_m\) can make (1) applicable.

## 3. Searching for short guards

For any divisor \(q\mid Q_m\), take \(G_m\) to be the periodic lift of the image of the exact CRT sieve \(F_m\bmod q\). This is the *smallest* periodic superset of period \(q\). Nothing is lost in searching divisors of \(Q_m\): for arbitrary \(q\), the image of a \(Q_m\)-periodic set modulo \(q\) is the pullback of its image modulo \(\gcd(q,Q_m)\), by CRT. Passing to that gcd leaves the guard and its width unchanged and can only decrease the first-cell charge. Thus a finite local score is
\[
 \min_{q\mid Q_m}\left(w_m(q)+\ell_m(q)/\log(2m)\right).
\]
A reciprocal-weighted summable score suffices. The test can use a projection of the solution set that is not the quotient sieve of any selected subfamily of earlier rules.

## 4. What cannot be inferred just from row widths

The \(O(\log m)\) threshold is sharp for unrestricted abstract periodic rows with no owner constraints. For every positive \(f(m)\to\infty\) one can have \(q_m\le f(m)\log(2m)\), \(\sum w_m/m<\infty\) and a first-cell union with no logarithmic density. Select all \(m\in[e^{L_j},e^{2L_j}]\) on lacunary scales where \(f(m)\ge2j^2\) throughout. Give these rows \(a_m=0,\ q_m=\lceil j^2\log(2m)\rceil,\ S_m=\{1\}\); leave other rows empty. The total width cost per scale is \(O(j^{-2})\), by integration of \(1/(m\log(2m))\). The first cells are exactly the distinct selected integers. At \(e^{2L_j}\) the current band alone contributes \(1/2+o(1)\) after logarithmic normalization. Immediately before \(e^{L_j}\), choose \(L_j\) large enough that all previous bands have normalized mass tending to zero.

Even with \(q_m=\lceil\log(2m)\rceil\), analogous abstract singleton rows on \([N_j,2N_j]\), with \(\sum_j1/\log N_j<\infty\), have a vanishing logarithmic first-cell average but positive natural upper first-cell density. Neither abstract construction realizes the rows as CRT first owners of an activated singleton system. In particular neither is a counterexample to the conjecture. The missing step is to force small projected widths and first-cell charge from the *shared earlier-rule geometry*, or to control the genuine first-cell union directly.
