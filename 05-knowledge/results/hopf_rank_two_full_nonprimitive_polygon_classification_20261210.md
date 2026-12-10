# Complete rank-two lattice-filter classification without primitive weights

2026-12-10 · Lagrange. **PROVED.** For a finite rank-two bank of nonzero lattice weights, allowing arbitrary nonprimitive weights and multiple weights on a line, the [finite-isotropy two-line test](https://github.com/eliottcassidy2000/math/commit/4cb6601639c660ac0edfc8ceef71b9b1e93b7a5c) fails exactly in the following case:

* There are exactly three unoriented lines.
* The longest weights on those lines, up to signs, are \(a,b,a+b\).
* Every weight on a line is an integral divisor, up to sign, of its longest weight.

In particular **every bank with four or more lines passes**, with no content or parity assumption. This extends the [primitive polygon argument](https://github.com/eliottcassidy2000/math/commit/872a4adddbbece698267540fd6c49fe91a0f24ce) and the [three-line divisor criterion](hopf_rank_two_mixed_content_and_divisor_triangles_20261210.md). The geometric consequence uses the existing finite-isotropy reduction and [Nienhaus–Wulle, Theorem E](https://arxiv.org/html/2610.22173v1#S1.ThmtheoremE): a passing fixed component contributes positively in the rank-two Euler-sign problem. The exceptional divisor triangles are obstructions to this method, not counterexamples to Hopf.

## Use the actual lattice witness to measure the side

Add both signs of every weight. Let \(V\) contain the two signed *longest* weights on each line, and put \(P=\operatorname{conv}(V)\), also the hull of the entire bank. For each longest weight \(a\), choose a weight \(b\) maximizing \(D=\det(a,b)>0\). Suppose every tested pair fails. There is a weight \(w=i a+j b\) in its lattice on a third line. Here \(i,j\) are nonzero integers. By maximality \(|j|\le1\); after changing the sign of \(w\), \(j=1\). Thus \(b,w\) are distinct points on the very same support line \(\det(a,x)=D\), and
\[
w-b=i a.
\]
So the corresponding face is a side parallel to \(a\). This equality uses a genuine lattice witness, not divisibility of a determinant as a substitute for lattice membership.

If the bank has \(r\) lines, the polygon now has at least \(2r\) sides, namely two for each of these parallel directions, and at most \(2r\) vertices. Thus all marks in \(V\) are vertices, and every side direction is marked. Moreover \(b,w\) above are both longest marks: a longer weight on either ray would exceed \(D\) on that support functional. They are consequently the two endpoints, so the side vector is an integer multiple of the *longest* weight \(a\), even when \(a\) is not primitive.

In fact \(|i|=1\). By central symmetry \((w-b)/2\) lies in \(P\), so radial maximality of \(a\) rules out \(|i|>2\). Equality \(|i|=2\) would express the vertex \(\pm a\) as the midpoint of the distinct points \(w,-b\) of \(P\). Thus each side vector, with orientation, is an actual mark in \(V\).

## Six sides and the divisor condition

Fix a vertex \(a\) and use coordinates with \(a=(1,0)\). The top and bottom horizontal sides each have width one because their side vector is \(a\) or \(-a\). At height zero the width is two, since the radial vertices are \(\pm a\). By concavity of slice width, it is strictly greater than one at every intermediate height. Hence \(\partial P\cap(a+\partial P)\) consists of just the two touching endpoint pairs on the top and bottom slices.

If the cyclic neighbors of \(a\) are \(p,q\), both are in that intersection: their differences from \(a\) are side vectors, hence marks. The point \(a-p\) is also in it, because the negative side vector is a mark and \((a-p)-a=-p\) is a mark. It cannot equal \(p\), since adjacent vertices are not on the same line. Therefore \(q=a-p\). The recurrence sends consecutive vertices \(p,a\) through
\[
p,\ a,\ a-p,\ -p,\ -a,\ p-a
\]
before returning. So there are exactly three lines, and the longest marks form the stated triangle.

Finally let \(a'=t a\), \(0<t\le1\), be any weight on the first line and pair it with the longest weight \(b\). If a third-line weight \(s(a+b)\), \(0<s\le1\), survives, its coefficient on \(b\) is \(s\), so \(s=1\); the coefficient on \(a'\) then requires \(1/t\) integral. The same argument for the other two lines yields the divisor conditions. Conversely, if they hold, any pair on distinct lines spans the corresponding two longest weights and therefore contains the remaining longest weight. This proves both directions.

There is a short search procedure: for each longest line test only **one** determinant-maximizing partner with any tie choice. If those pairs fail, the polygon conclusion still holds, and one nondivisor on any of its three rays gives a passing pair with another longest weight. It is not necessary to search every possible pair of weights. For an effective representation the longest weights need not span the full character lattice, unlike the primitive exception: for example, the three weights \(e_1,e_2,e_1+e_2\) together with their triples fail the test, although the entire bank spans \(\mathbb Z^2\).
