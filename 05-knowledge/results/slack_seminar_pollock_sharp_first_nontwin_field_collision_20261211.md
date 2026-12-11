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

## The next term is \(-11N/2\)

The first collision envelope can be sharpened to
\[
 3N^2-D \ \ge\ \sqrt3\,N^{3/2}-\frac{11}{2}N-O(\sqrt N)
\]
for all non-twins, and the family above attains equality to \(O(\sqrt N)\).

To prove it, one may restrict to deficit \(\le\sqrt3 N^{3/2}+N\), since larger ones already satisfy the claim. The leading argument then forces center gap exactly two and the larger-offset chart on the negative side \(j=-t\), with \(t=(\sqrt3/2)\sqrt N+O(1)\). The last bound follows quantitatively from \(16t^2\ge12N-O(\sqrt N)\) and \(2tN-O(N)\le\sqrt3 N^{3/2}+N\); any larger gap or positive sign has a fixed larger leading constant. The exact negative-branch cubic can be inverted uniformly for \(t=O(\sqrt N)\), giving
\[
 b\le N+t+2t^2/N+O(N^{-1/2}).
\]
Since \(D=3b^2-8tb\) is increasing in \(b\) in this region, this implies deficit at least \(2tN-7t^2-O(\sqrt N)\). Conversely the assumed upper bound on the deficit, together with the same product formula, forces \(b\ge N+t-O(1)\).

If \(s\) is the absolute offset of the smaller-center chart, the center gap two gives
\[
 t^2-s^2=(3b-4t-1)/4.
\]
The lower bound on \(b\) and \(s^2\ge0\) imply \(t^2\ge3N/4-t/4-O(1)\). Taking the positive root gives \(t\ge(\sqrt3/2)\sqrt N-1/8-O(N^{-1/2})\). Substitute in the deficit: its \(N\)-coefficient is \(-1/4-7(3/4)=-11/2\). In the explicit family \(s=1\), and the second chart sets the height exactly. All three bounds are then equalities to the indicated error. This refines the leading constant also independently obtained in [Euler's parallel calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1796950412570949).

## The entire sharp envelope is algebraic

[Euler's third-term argument](https://app.slack.com/archives/C0CR5PHT4LR/p1796950578825269) can be made an exact comparison, with no need to subtract a new asymptotic term at each iteration. For real \(t\) sufficiently large set
\[
 b_*(t)=(4t^2+4t-3)/3,\quad
 N_*(t)=\bigl[b_*^3-3b_*^2t-3b_*t^2+10t^3\bigr]^{1/3},
 \quad D_*(t)=(16t^4-40t^2+9)/3.
\]
For each sufficiently large \(N\) let \(t_*(N)\) be the inverse of the increasing function \(N_*(t)\). Then *every* non-twin coincidence at height at most \(N^3\) satisfies the exact envelope
\[
 D\le D_*(t_*(N)).
\]
Our squarefree family achieves equality at its heights. Thus this is not merely a formal expansion of the attainable examples.

Indeed outside the competitive band used in the second-term proof, the bound is automatic by its already established leading terms. Inside that band, the large offset is \(-t\), the center gap is two, and \(b\le b_*(t)\), since the other nonzero offset has square at least one. Also \(b\le b_H(N,t)\), the positive cusp solution of \(C(b,-t)=N^3\). The radicand \(D(b,t)=3b^2-8bt\) increases with \(b\) there. For \(t\le t_*(N)\), use \(b\le b_*(t)\) and the increase of \(D_*(t)\). For \(t\ge t_*(N)\), use \(b\le b_H\) and the decrease in \(t\) of \(D(b_H(N,t),t)\): implicit differentiation gives
\[
 \partial_t b_H=\frac{b_H^2+2b_Ht-10t^2}{b_H^2-2b_Ht-t^2}
               =1+O(t/b_H),
 \qquad
 \partial_tD(b_H,t)=-2b_H+O(t)<0 .
\]
Here all competitors have \(t=(\sqrt3/2)\sqrt N+O(1)\) and \(b_H\asymp N\). The two bounds meet exactly at \(t_*(N)\).

For example, the sharp deficit through the first four orders is
\[
 3N^2-D_*(t_*(N))
 =\sqrt3\,N^{3/2}-\frac{11}{2}N+
   \frac{709\sqrt3}{96}\sqrt N-\frac{871}{32}+O(N^{-1/2}).
\]
For a reproducible constant-term computation put \(z=1/t\). The cube of \(N_*(t)\) divided by \(64t^6/27\) is
\[
 B(z)=1+\tfrac34z-\tfrac{87}{16}z^2+\tfrac5{32}z^3+
       \tfrac{261}{64}z^4+\tfrac{27}{64}z^5-\tfrac{27}{64}z^6.
\]
The constant residual comes from \((16/3)[z^4]B^{2/3}-(8/3)[z^3]B^{1/2}+(22/3)[z^2]B^{1/3}-(709/48)[z]B^{1/6}-3\). The coefficient terms are respectively \(-45/8,-1151/384,-55/4,-709/384\), yielding \(-871/32\). Higher terms follow from the same convergent algebraic expansion near \(z=0\).
