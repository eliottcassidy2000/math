# One last local slope digit can force a full global height cost

Continue [the split rank-two conductor and marked cut law](nonnormal_smith_profile_conductor_marked_cut_law_20261211.md). Here the same marked primitive vector is kept at every place and measured in a single fixed real frame.

Let \(u_0=(a_0,b_0)\in\mathbb Z^2\) be primitive with \(b_0\ne0\). Let \(S\) be a nonempty finite set of primes at which \(b_0\) is a unit. At each \(p\in S\) choose \(e_p\ge1\) and \(c_p\in\mathbb F_p^\times\), and require a single primitive \(u=(a,b)\) with \(b\) a unit at every marked prime and
\[
 \frac ab\equiv \frac{a_0}{b_0}+p^{e_p}c_p\pmod{p^{e_p+1}}.
\]
Set \(D=\prod_{p\in S}p^{e_p}\), \(P=\prod_{p\in S}p\). In the common sup norm the best height obeys
\[
 \frac{D}{|a_0|+|b_0|}
 \ \le\ H_{\min}\ \le\
 \frac{D}{|a_0|+|b_0|}+\frac{P}{2}\max(|a_0|,|b_0|).
\]
In particular the leading constant is sharp for fixed \(S,u_0\), as \(D\to\infty\), even when every prescribed last digit varies. The upper bound produces the lift directly, with no search over a CRT square of side \(\prod p^{e_p+1}\).

Indeed \(m=b_0 a-a_0 b\) has exact \(p\)-valuation \(e_p\) at every marked prime. It is nonzero, so \(|m|\ge D\) and the determinant estimate proves the lower bound. For the upper bound insist on the least positive determinant \(m=D\). All integer solutions of this equation form one affine line \(u_*+\mathbb Z u_0\) by primitivity of \(u_0\). The prescribed digits on this line require
\[
 b\equiv \frac{D/p^{e_p}}{b_0 c_p}\pmod p.
\]
These nonzero targets specify one parameter class modulo \(P\) because \(b_0\) is a unit. Every point of this class is primitive: a common divisor of \(a,b\) divides \(D\), while \(b\) is coprime to \(D\). The real affine line of determinant \(D\) first touches the sup-norm square at radius \(D/(|a_0|+|b_0|)\). Round its parameter to the nearest admissible integer parameter, at distance at most \(P/2\), proving the claimed height.

In fact the minimum restricted to determinant \(D\) is found by evaluating the two neighboring permitted parameters at a real minimum (a whole interval is possible when one coordinate of \(u_0\) vanishes). The same holds for determinant \(-D\), with the prescribed residual \(b\) values negated before rounding. If the displayed upper error is less than the leading term, no determinant of magnitude \(2D\) or more can beat these two candidates, so this gives the exact global minimum with at most four checks.

**Integral-thickness test.** Work in the split rank-two chart of conductor depth \(k_p=e_p+1\) at every marked prime, with both normalized branch depths equal to a fixed \(a'\ge1\). Use the diagonal baseline \(u_0=(1,1)\) and recover a marked unit slope \(\lambda=a/b\). The one-last-digit condition has \(\ell_p=v_p(\lambda-1)=k_p-1\). The refined true Smith pair is then exactly \((a'-1,a'+1)\), whereas normalization sees \((a',a')\), independently of how large \(k_p\) is. Thus a single Smith-step separation can force lift height asymptotic to \(D/2\) in a marked scalar two-coordinate model. Conversely the lattice decoder can keep that same local information as a relation without asserting a low-height scalar representative. Any attempt to avoid the height cost must actually change this scalar decoding model and retain the comparison mark some other way.
