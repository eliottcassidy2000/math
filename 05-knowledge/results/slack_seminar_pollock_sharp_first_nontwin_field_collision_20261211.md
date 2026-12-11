# The sharp first non-twin Pollock collision is at sqrt(3) times H^(1/2)

December 11, 2026. [Euler's first new factorization scale](https://app.slack.com/archives/C0CR5PHT4LR/p1796950398188009) identifies \(H^{1/2}\) as the scale where coincidences beyond the microscopic orientation twins first occur. The leading coefficient is \(\sqrt3\). This is a statement about repeated fields in the exceptional positive Pollock cubic, not about which integers are Pollock sums.

Let \(N=H^{1/3}\). Call two cusp charts non-twins if they give the same squarefree \(D\) but are not identical and do not exchange the two monic factor positions after moving the factor \(3\). Then for any sequence of such coincidences as \(H\to\infty\),
\[
 \liminf \frac{3N^2-D}{N^{3/2}}\ge \sqrt3.
\]
There are infinitely many coincidences attaining the limit \(\sqrt3\).

## Lower bound from the odd centers

We may restrict to bounded normalized deficit. Euler's envelope forces the maximal dyadic chart, both cofactors 1, and \(|b-N|,|j|=O(\sqrt N)\) in the factors \(b,3b+8j\), with \(b\) odd. The exact cubics of [the microscopic law](slack_seminar_pollock_microscopic_cusp_law_and_field_twins_20261211.md) give, writing \(h=b-N\),
\[
 h\le-2j+O(1)\quad (j>0),\qquad h\le-j+O(1)\quad (j<0).
\]
Since \(3N^2-D=-(6h+8j)N+O(N)\), every chart satisfies
\[
 3N^2-D\ge 2|j|N-O(N).
\]
Put \(C=3b+4j\), an odd center, so \(C^2-16j^2=3D\). Equal centers imply equal \(|j|\); the two sign choices are precisely the old twins (for opposite signs the necessary shift is integral exactly when \(3\mid j\)). Otherwise the odd centers differ by at least two. For the larger center \(C_2\), we have
\[
 16(j_2^2-j_1^2)=C_2^2-C_1^2
 \ge2(C_2+C_1)=12N+O(\sqrt N).
\]
It follows that \(|j_2|\ge(\sqrt3/2-o(1))\sqrt N\); combining with the chart deficit proves the lower bound. If normalized deficit is unbounded on a subsequence it cannot reduce the liminf.

## Sharp examples with one bounded offset and one large negative offset

Take \(t=9u\) and the two offsets \(j_1=1,\ j_2=-t\). Write \(\Delta=t^2-1\); centers \(C_1=4\Delta-1,C_2=4\Delta+1\) differ by exactly two and satisfy the common-\(D\) identity. The two factor pairs are explicitly
\[
 \begin{aligned}
 (b_1,d_1)&=\bigl((2t-3)(2t+3)/3,\ (2t-1)(2t+1)\bigr),\\
 (b_2,d_2)&=\bigl((2t-1)(2t+3)/3,\ (2t+1)(2t-3)\bigr).
 \end{aligned}
\]
Both have \(d_i=3b_i+8j_i\). Their product is
\(D=3(6u-1)(6u+1)(18u-1)(18u+1)\).
The four displayed linear factors are odd and prime to 3. They are pairwise coprime: before dividing the \(2t\pm3\) factors by 3, any shared odd prime divides one of the differences 2,4,6. At an odd prime at least 5, imposing squarefreeness of the four linear factors excludes at most four residues modulo its square, strictly fewer than all residues. The elementary linear squarefree sieve gives positive density of \(u\) for which all four are squarefree: a finite CRT sieve has a positive product, and the large-prime square tails are \(O(X/P+\sqrt X)\) on \(u\in[X,2X]\). Then \(D\) is squarefree and both chart factor pairs are coprime.

For each such \(t\), choose \(H\) to be the larger of the exact two chart heights. The cube root of the first chart height is \(b_1+2+O(t^{-2})=4t^2/3+O(1)\). The second, negative-offset chart has cube root \(b_2-t+O(1)=4t^2/3+t/3+O(1)\) by its exact cubic \(b^3+3b^2 j-3bj^2-10j^3\). Thus the second determines \(H\) for large \(t\), and has \(h=t+O(1)\). Its deficit is
\[
 3N^2-D=2tN+O(N),\qquad N\sim 4t^2/3,
\]
so the normalized deficit tends to \(\sqrt3\). Both charts are strictly positive, not cusp endpoints, and their unequal centers ensure they are not twins. This proves sharpness at the actual squarefree field level.
