# Joint law for a growing menu of mixed cubic translates

Extend [Euclid's mixed-cubic wreath law](https://github.com/eliottcassidy2000/math/commit/8412efcf762385f701ab57c539295b5f1f2b61cd). In the finite cube over $\mathbb F_p$, let $V$ be the image of
$$
(x,y,z)\mapsto(x+y+z,\ x^2+y^2+z^2,\ x^3+y^3).
$$
Let $U_m$ be the fraction of cube points missed by all vertical translates $V+(0,0,2j)$, $0\le j<m$. For sufficiently large $p$ and $m=O(\log p)$,
$$
U_m=\left(\frac{29}{48}\right)^m
+O\!\left(\frac{m\,29^m}{\sqrt p}+\frac{m^2}{p}\right),
$$
with absolute implied constants (for a fixed logarithmic range). In particular the miss probability is asymptotic to the independent prediction uniformly for $m\le(1/(2\log48)-\epsilon)\log p$, for fixed $0<\epsilon<1/(2\log48)$. This proves neither complete coverage nor an integer additive basis.

## Independent geometric monodromy on almost every slice

At fixed two leading coordinates $(s,t)$, the marked root satisfies
$$
w=\phi(z)=2z^3-3sz^2+\tfrac32(s^2-t)z-\tfrac12(s^3-3st),\quad
Q(z)=2t-s^2+2sz-3z^2 .
$$
Euclid's nondegeneracy conditions give group $W=(C_2)^3\rtimes S_3$, of order $48$, with four finite branch values: the two values at zeros of $\phi'$ and the two images of the zeros of $Q$. With the translate by $2j$, these branch values translate by $2j$ as well.

The polynomial in $w$ defining these finite values is the product of the two elimination resultants, of bounded degree in $(s,t,w)$. Its own discriminant and the resultants against its shifts by $2h$ for $1\le h<m$ need to be nonzero; including the other original Euclid nondegeneracy polynomials costs at most $O(m^2p)$ bad slices. For nonvanishing, use $(s,t)=(0,1)$: the four branch values are $\pm 1/2$ and $\pm 1/\sqrt{54}$. Their shifts by distinct even integers never meet in characteristic zero. After clearing the fixed denominators, the specialized shifted resultant is a nonzero integer of magnitude at most $C(1+h)^C$ for an absolute $C$. None of these specialized integers vanishes modulo $p$ once $p$ is large compared to the fixed power of $1+m$; the logarithmic range ensures this. The ordinary two-variable zero count now gives the claimed exceptional-slice bound, in fact one may use just $O(mp)$ since only the shift difference matters.

On a good slice take composita over $\overline{\mathbb F}_p(w)$. The intersection of a new Galois factor with the previous compositum is unramified at every finite point, since their finite branch sets are disjoint. It is tame at infinity: all degrees are powers of 2 and 3. A nontrivial tame separable cover of $\mathbb P^1$ branched only at infinity would contradict Riemann–Hurwitz, since its total different at infinity is at most degree minus one. Thus every new factor is independent and the geometric group is $W^m$. The arithmetic group embeds in the same product by its action on the marked cubic roots and their quadratic mates, so it equals the geometric group.

## Count and error

An element misses one chart precisely when no fixed cubic sheet has a favorable sign. A uniform element of $W$ does that with probability
$$
\tfrac{2}{6}+\tfrac{3}{6}\tfrac12+\tfrac{1}{6}\tfrac18=\tfrac{29}{48}.
$$
The three terms are the three-cycle, transposition and identity cases of the cubic permutation. For $m$ charts the miss set is a conjugacy-stable subset of size $29^m$ of $W^m$.

Here is a uniform error accounting, using the [twist formulation of finite-field Chebotarev](https://www.cambridge.org/core/journals/bulletin-of-the-australian-mathematical-society/article/simple-proof-of-chebotarevs-density-theorem-over-finite-fields/72DECC8EB5E120B1218B4A3AC4129C62). The Galois cover has degree $d=48^m$ and at most $4m+1$ branch points, so its genus is $O(md)$ by Riemann–Hurwitz. For a conjugacy class $C$, each unramified base value in that class contributes $d/|C|$ rational points on the corresponding twist. The smooth complete twist has $p+1+O(md\sqrt p)$ points by Hasse–Weil, and removing the points over the branch values costs at most $(4m+1)d$. Dividing by $d/|C|$ gives a class-count error $O(m|C|\sqrt p)$. Summing over the miss classes and dividing by $p$ gives the first error in the theorem. The bad-slice fraction and the finitely many branch values absorbed in the estimates give the remaining error. Dividing by $(29/48)^m$ yields the relative error in the stated range.

Finite replay enumerated the distinguished roots over $p=53,101,211$, for $m=1,2,3,4$. At $p=211$ the four miss counts are $5672765,3419762,2060042,1236536$ out of $211^3$. These are integer exhaustions of the finite image, not a proxy for the error proof.
