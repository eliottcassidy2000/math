# The grouped non-Pell torus: every unit edge and its exact chromatic number

In the [unbalanced triangular torus construction](hadwiger_even_unbalanced_torus_beats_balanced_20261210.md), for \(k\ge3\) let \(m=2k+2\) and assume \(k^2-1\ne3b^2\) for every integer \(b\). Use the grouped word \(u^kv^kw^2\) for both factors, with
\[
 u=(1+i\sqrt{k^2-1})/k,\quad v=\bar u,\quad w=-1.
\]
The \(m^2\) points are \(z_i+\omega z_j\), \(0\le i,j<m,\ \omega=e^{i\pi/3}\), where the \(z_i\) are the walk vertices. The previous injectivity proof applies. This note counts **all** unit pairs, not only the originally designated torus edges, and proves that the full induced unit-distance graph has
\[
             \chi=
             \begin{cases}
               4,&6\mid k,\\
               3,&6\nmid k .
             \end{cases}
\]
For even \(k\) the overlooked contacts are governed by an Eisenstein norm. The Pell realizations with reordered words are [separate](lagrange_hadwiger_even_pell_torus_cases_complete_20261210.md) and not classified here. Neither the construction nor its exact chromatic numbers improve the plane-wide Hadwiger–Nelson bound.

## Separate irrational and rational coefficients of a contact

Put \(D=k^2-1\) and write a walk vertex as \((s+i\sqrt D\,t)/k\), with \((s,t)\) integral. Its first chain has \(s=0,\ldots,2k\), \(t=\min(s,2k-s)\); the remaining closing vertex is \((k,0)\). For differences \((s,t),(s',t')\) in the two factors, squared distance one is equivalent to
\[
 ts'-st'=0,\qquad
 Q(s,s')+D Q(t,t')=k^2,\qquad Q(x,y)=x^2+xy+y^2 .
\]
Indeed the omitted term in the squared-distance numerator is \(\sqrt{3D}(ts'-st')\), irrational unless its integer coefficient vanishes. Thus \(Q(t,t')\) is either 0 or 1. In the latter case \(Q(s,s')=1\) too, and the parallelism equation forces the two ordered coordinate pairs \((s,s')\) and \((t,t')\) to agree up to sign. Consequently the two factor differences are zero or short unit differences of the same \(u\)- or \(v\)-type, with opposite orientations when both occur. In the grouped word these short unit differences occur only along the original \(u,v\) steps: consecutive \(s\) on the short chain already means consecutive vertices, and the midpoint \((k,0)\) cannot have a short unit difference to a chain vertex since its nearest \(s\)-neighbors have height \(k-1>1\).

If \(Q(t,t')=0\) then \(t=t'=0\) and \(Q(s,s')=k^2\). The signed horizontal differences available in a factor are 0, \(\pm k,\pm2k\) from height zero, and all nonzero even integers between \(-2k+2\) and \(2k-2\), one unordered chain pair per positive difference length. The norm bounds \(|s|,|s'|\le2k/\sqrt3\), so \(\pm2k\) are irrelevant. For odd \(k\) the two differences cannot both be even; if one is \(\pm k\), the other is forced to be 0 or its negative. Thus at odd \(k\) **there are no extra contacts**: every edge is one of the designated axial and diagonal torus edges.

## The exact count, including Eisenstein contacts

For even \(k\), the norm equation forces both \(s,s'\) even, since \(Q\) is nonzero on every nonzero binary pair. Every solution is realizable: the coordinate bound \(2k/\sqrt3<2k-2\) for even \(k\ge4\) puts every even coordinate in the available horizontal range. The six axis or opposite-axis solutions with a coordinate \(\pm k\) use the unit horizontal pairs. There are three such pairs in each walk: the two original closing steps and the chord joining \((k/2,k/2)\) to \((3k/2,k/2)\). All other norm solutions have nonzero coordinates distinct in absolute value from \(k\), so each determines one oriented edge, since its two signed horizontal differences each determine a unique ordered chain pair.

Write
\[
       R(k)=\prod_{p\equiv1\ (\mathrm{mod}\ 3)}(2v_p(k)+1).
\]
The equation \(Q(s,s')=k^2\) has \(6R(k)\) ordered signed solutions. In the Euclidean Eisenstein integer ring, this is the norm of \(s-\zeta s'\), \(\zeta=e^{2\pi i/3}\). The six units supply the factor six; the inert prime factors \(p\equiv2\bmod3\) and the prime above ramified 3 have forced exponents, while each split prime's two exponents sum to \(2v_p(k)\). These splitting rules follow from the roots of \(x^2+x+1\) modulo \(p\); Euclidean division follows by rounding to the hexagonal lattice. Removing the six ordinary solutions and identifying simultaneous negatives leaves \(3(R(k)-1)\) extra horizontal-norm pairs. This last count is separate from the new unit chord in each walk.

Let \(h=2\) for odd \(k\) and \(h=3\) for even \(k\), the number of horizontal unit pairs in a factor walk. There are \(2m(2k+h)\) contacts varying only one factor. For each pair of unordered walk edges of the same type (one in each factor), exactly one of the two corresponding diagonals is unit: their lengths are \(|1-\omega|=1\) and \(|1+\omega|=\sqrt3\). This gives \(2k^2+h^2\) mixed unit-step contacts. Thus the complete number of edges is
\[
 \begin{cases}
  2m^2+2k^2+4,&k\text{ odd},\\
  2m(m+1)+2k^2+9+3(R(k)-1),&k\text{ even}.
 \end{cases}
\]
For \(k=14\) it is 2267; six are nontrivial Eisenstein contacts. For \(k=42\) it is 18507, again with six of that kind, but the graph requires four colors.

## Three colors and the obstruction to three

Every graph contains a triangle from two \(u\)-edges and their unit diagonal. If \(3\nmid k\), color \((i,j)\) by \(s_i-s_j\bmod3\). For any unit edge the real-coordinate differences satisfy \(Q(s,s')=1\) or \(k^2\), and \(Q(s,s')=(s-s')^2\bmod3\). Thus this gives exactly three colors.

If \(k\) is odd and \(3\mid k\), take instead the height
\[
                   h(i,j)=i-j-2\left\lfloor\frac{i-j+k}{m}\right\rfloor
                                  \quad(\bmod 3).
\]
A horizontal or vertical step changes the integer height by \(1\) or \(-1\), and shifting an index by \(m\) changes the height by \(\pm 2k\), a multiple of three. Every diagonal lies in a square of one matching-type block \(I\times I\), where \(I\) is one of the walk intervals \([0,k],[k,2k],[2k,m]\) (use unwrapped indices). There \(i-j\in[-k,k]\), so the floor is zero and a diagonal changes the integer height by \(\pm2\). There are no extra chords for odd \(k\), proving the remaining three-color cases.

Now suppose \(6\mid k\) and a three-coloring exists. Lift the color increments on the axial grid to \(\pm1\) integers. Around each square their sum is an even multiple of three of magnitude at most four, hence zero. On the infinite grid these increments integrate to an integer height, with periods \(W_i,W_j\in6\mathbb Z\) across the horizontal and vertical \(m\)-cycles (each is a sum of \(m\) odd increments, divisible by three). Within each matching-type block the triangulated squares force one common slope \(\sigma(i-j)\), \(\sigma=\pm1\), plus a constant. For one square this follows from proper coloring of its two triangles and the zero integer square sum; neighboring squares share an edge fixing the sign. The blocks meet at successive diagonal junctions, so all these constants agree and may be set to zero, and \(W_i+W_j=0\).

The \(u\) and \(v\) block signs must agree. Otherwise, on the row \(j=k\) the vertices \(i=0,2k\) have equal integer heights. A horizontal wrap path of length two from \(2k\) to \(m\) gives \(|W_i|\le2\), hence \(W_i=0\). But \(w\) shares its sign with at least one of \(u,v\). Along the row of their common junction these two consecutive blocks then give a height change of magnitude \(k+2\) between the two outer endpoints. The complementary arc has length \(k\); with zero winding it cannot realize that change. This argument also applies across the repeated period, since \(W_i+W_j=0\). Thus the \(u,v\) signs agree. On the same junction row \(j=k\) the extra horizontal chord joins \(i=k/2\) and \(i=3k/2\). With equal signs their integer height difference is \(\pm k\), giving identical colors because \(3\mid k\). This contradiction excludes three colors.

## Four colors even with all exotic norm contacts

For any even \(k\), put \(d=2^{v_2(k)}\), \(b(s)=\lfloor s/d\rfloor\bmod2\), and work with two color bits \(e,f\). Assign to a vertex with factor coordinates \((s,t),(s',t')\) the sum
\[
 \big[(b(s)+b(t))e+(t\bmod2)f\big]
            +\big[(t'\bmod2)e+(b(s')+b(2k-t'))f\big].
\]
For short steps the first bracket always toggles \(f\), and the second always toggles \(e\). In addition the first bracket changes by exactly \(f\) on a \(u\)-step (since \(s=t\)), and the second changes by exactly \(e\) on a \(v\)-step (since \(s'=2k-t'\)). Thus axial short contacts separate colors and, for each matching short type, the two bit increments differ, so mixed short contacts also separate colors.

For horizontal contacts the factor heights do not change. If \(Q(s_{\rm diff},s'_{\rm diff})=k^2\), take out the largest common power of two from the coordinate differences. The remaining pair has odd norm, since \(Q\) is nonzero for every nonzero binary pair. Hence both differences are divisible by \(d\) and at least one of their quotients by \(d\) is odd. These quotients toggle their respective bits \(e,f\). This checks every horizontal contact in one step, including all exotic Eisenstein representations. The resulting four-coloring is optimal in the \(6\mid k\) case.

The exact distance equation and the stated colorings were replayed by integer enumeration for the non-Pell values \(3\le k\le22\) and at \(k=24,27,30,42,54,66,84,90\). A replay only needs ordered factor differences with \(|t|,|t'|\le1\), by the norm equation.
