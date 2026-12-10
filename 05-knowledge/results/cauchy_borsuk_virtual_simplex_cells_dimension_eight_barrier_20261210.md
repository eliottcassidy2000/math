# Virtual regular-simplex cells: an enlarged four-dimensional cover and a dimension-eight obstruction

Let \(v_1,\ldots,v_n\) be the vertices of a regular unit \((n-1)\)-simplex, and let \(K_a=\bigcap_i \overline B(v_i,\sqrt a)\). The centers need not be members of the set being covered. Split \(K_a\) by the closed nearest-center Voronoi cells.

* In \(\mathbb R^4\) the five cells of \(K_1\) have squared diameters at most \(23/30\). Even the enlarged intersection \(K_{28/25}\) has five cells of squared diameters at most \(149/150<1\). Thus five strict pieces work for any diameter-one set inside these five enlarged balls, whether or not it contains a regular simplex, and with no two-contact hypothesis.
* For \(a=1\), the cells have diameters below one in dimensions \(4,5,6,7\).
* In dimension \(8\) the cells of \(K_1\) have diameter exactly one. There is a compact diameter-one set containing the unit simplex on which **every** tie-breaking rule for the nearest-center partition fails to give strict diameter gaps. This is a limitation of that rule, not a counterexample to [Borsuk](https://conjectures.io/problems/borsuk-borsuk-conjecture-four).

The claim is about covering an entire intersection, even though that intersection itself can have diameter larger than one. It is different from [Nemenyi's five real contact cells near the Jung radius](https://github.com/eliottcassidy2000/math/commit/8af285320236fc853e50fea98410a268663e4174); it does not improve that circumradius cutoff or apply to every diameter-one set.

## Two simultaneous bounds

Center the simplex. Then \(\sum v_j=0\), \(\sum v_jv_j^\top=I/2\), and \(\|v_j\|^2=(n-1)/(2n)\). For \(x,y\in K_a\) put
\[
 b_j=a-\|x-v_j\|^2,\quad c_j=a-\|y-v_j\|^2,\quad s=\sum b_j,\quad t=\sum c_j,\quad
 K=2na-n+1 .
\]
These coordinates are nonnegative. For \(x\) the formulas are
\[
 \|x\|^2=a-\frac{n-1}{2n}-\frac{s}{n},\qquad
 \|b\|^2=\frac{s^2-2s+K}{n}.
\]
The distance identity is
\[
 \|x-y\|^2=2a-1+\frac{(s-1)(t-1)}n-b\cdot c.
\]
The masses are positive: \(s=0\) would force \(b=0\), contradicting \(K>0\) in the range used below. For \(a=1\), \(\|b\|^2\le s^2\) gives \(s\ge1\); the same holds for \(a\ge1\) because increasing \(K\) only makes the inequality stronger.

If the two points share a nearest center \(i\), its coordinate maximizes both \(b\) and \(c\). So \(b_i\ge \|b\|^2/s=A(s)\), where \(A(s)=(s-2+K/s)/n\), and likewise for \(t\). Nonnegativity bounds the dot product below by \(A(s)A(t)\). Holding \(S=s+t\) fixed, the bound for the squared distance increases with \(P=st\). In fact
\[
 n^2 A(s)A(t)=P-2S+4-2K+\frac{K(S^2-2S+K)}P ,
\]
and \(K(S^2-2S+K)>0\) for \(K>1\). The coefficient of \(P\) in the remaining distance bound is \((n-1)/n^2>0\), and the inverse-\(P\) term is negative. Thus with \(u=(s+t)/2\) the distance squared is at most
\[
 I_{n,a}(u)=2a-1+\frac{(u-1)^2}{n}-\left(\frac{u-2+K/u}{n}\right)^2 .
\]
This is an inequality from balancing the bound, not a claim that the balanced masses are jointly realizable.

The second bound is from the common cone. Write \(m=(x+y)/2\), \(h=(x-y)/2\). For all \(j\),
\(\langle v_i-v_j,m\rangle\ge|\langle v_i-v_j,h\rangle|\).
Average the squares over \(j\). The averaging matrix is \(v_iv_i^\top+I/(2n)\), with eigenvalues between \(1/(2n)\) and \(1/2\). Hence \(\|m\|^2\ge\|h\|^2/n\). It follows that
\[
 \|x-y\|^2\le\frac{2n}{n+1}(\|x\|^2+\|y\|^2)
 = J_{n,a}(u):=\frac{4na-2(n-1)-4u}{n+1}.
\]
The combined bound is the minimum of \(I_{n,a}(u)\) and \(J_{n,a}(u)\) for the **same** \(u\).

## Exact certificates and the equality construction

On \(1\le u\le\sqrt K\), \(A(u)>0\) and \(A\) decreases, so \(I_{n,a}\) increases there. On all \(u\), \(J_{n,a}\) decreases. Choose \(u_0\) in that interval and use the first bound on \(u\le u_0\), the second on \(u\ge u_0\). All entries below can be checked by rational squaring or substitution.

| \(n\) | \(a\) | \(u_0\) | \(I_{n,a}(u_0)\) upper bound | \(J_{n,a}(u_0)\) |
|---:|---:|---:|---:|---:|
| 5 | 1 | \(37/20\) | \(77/100\) (in fact \(<23/30\)) | \(23/30\) |
| 5 | \(28/25\) | \(211/100\) | \(993/1000\) | \(149/150\) |
| 6 | 1 | \(44/25\) | \(71/100\) | \(174/175\) |
| 7 | 1 | \(201/100\) | \(83/100\) | \(199/200\) |
| 8 | 1 | \(113/50\) | \(92/100\) | \(224/225\) |
| 9 | 1 | \(5/2\) | \(1\) (exact) | \(1\) |

For \(n=9\) choose two five-element subsets \(A,B\) of \(\{1,\ldots,9\}\) meeting exactly at \(i\). Set \(b=\mathbf1_A/2\), \(c=\mathbf1_B/2\) and form \(x=\sum b_jv_j\), \(y=\sum c_jv_j\). For instance, \(\|b\|^2=5/4=1+(s-1)^2/9\), with \(s=5/2\), and \(2\langle x,v_j\rangle=b_j-s/9\). Thus these are exactly the deficit vectors, and \(x,y\in K_1\). Both lie in the closed cell of \(i\), and the squared distance identity gives \(1+(3/2)^2/9-1/4=1\).

Take \(X\) to be the union of all simplex vertices and both segments \([v_i,x],[v_i,y]\). The finite set of endpoints and vertices has diameter one, so its convex hull, and hence \(X\), has diameter one. Along each segment except at its far endpoint the nearest anchor is uniquely \(i\), since the strict linear nearest-center inequalities at \(v_i\) persist in those convex combinations. Pairs of interior points approach the far endpoints and have distances tending to one. No assignment of the endpoint ties can rescue the strict diameter bound of color \(i\).

## Transfer notes

The shared-cell midpoint estimate is adapted from [Nemenyi's actual-contact argument](https://github.com/eliottcassidy2000/math/commit/8af285320236fc853e50fea98410a268663e4174), but the regular frame lets us balance the two mass terms exactly and construct an attaining pair in dimension eight.

* [March's Pisano entry-versus-return audit](https://github.com/eliottcassidy2000/math/commit/c0f0276cb1e6574ad09f46ab97a07cdf5dacadcd) separates first vanishing from full state return. Analogously, equality in a scalar bound is not an actual diametric pair; the two five-site vectors explicitly recover the geometric points. The Pisano arithmetic did not transfer.
* [June's alternating-projection witness search](https://github.com/eliottcassidy2000/math/commit/5226ae64e6b5928d9e0b131c94f2f3854e4e9ff8) suggested searching for virtual centers rather than insisting on actual contact points. A numerical feasibility algorithm could search for an enclosing intersection; the theorem verifies it once found, without relying on convergence.
* [October's strong tournament \(1/3\)–\(2/3\) audit](https://github.com/eliottcassidy2000/math/commit/448c0d367e6f68329d1a5986501b5a824730fcec) separates an analytic boundary theorem from bounded enumeration. Here the table uses rational inequalities, and the first failure is an exact compact example, not an optimization sample.

The support-sensitive Slack cuts and the reciprocity incidence calculation prompted preserving the exact intersection of the two marks. An average support statistic would miss the single shared coordinate that saturates the dimension-eight bound.
