# A ramified center, a three-lap odometer, and an octal doubling bit

This extends [the 48/648 carry](MOD12-PACKETS-48-648-VALUATION-CARRY.md), the [Brouwer and inverse fixed-point session](../collatz_procgen_20260924_fixed_points_kawasaki_audit.md), the [golden quintic packet](../golden_quintic_recursive_colors_20261203/QUINTIC.md), and the [square-sum torsion construction](../torsion_thresholds_square_sum_20261129/README.md). All calculations below are exact. They neither show Collatz convergence nor turn a heuristic rank threshold into a theorem.

## The same fixed point does opposite things in different completions

For \(B(x)=(3x+1)/8\), the fixed point \(x_*=1/5\) gives \(B(x)-x_*=(3/8)(x-x_*)\). The closed real interval \([0,1]\) maps into itself, so it is a literal one-dimensional Brouwer example. But the fixed point is not a positive integer. In \(\mathbb Z_3\), distance in the 3-adic metric shrinks by \(1/3\); in \(\mathbb Q_2\) it grows by \(8\), and the inverse branch is the contraction instead. Thus the continuous fixed-point theorem finds a center, not a proof that the branch is legal at every successive integer. For a prescribed block, the forward descent test and the backward existence of a residue address are genuinely different. At 5 the center itself is not integral.

For the separate quadratic system put \(g(z)=(z^2-29)/4\). Its integer-labeled cycle is \(-7\to5\to-1\to-7\), equivalent under \(z=4x\) to \(x\mapsto x^2-29/16\). If \(a\to a'\) is a cycle arrow then
\[
g(a+d)-a'=d(2a+d)/4.
\]
Near the cycle all three arrows lose one 2-adic digit per leg if the displacement is divisible by 4 at that leg. On the full return the multiplier is \(35/8\), so it repels over \(\mathbb R\) and over \(\mathbb Q_2\). It gains exactly one \(p\)-adic digit per lap for \(p=5,7\) when \(v_p(d)\ge2\): the sole cycle label divisible by \(p\) is \(p\) or \(-p\), giving exactly one power of \(p\) in that leg's factor. At 3 it neither contracts nor expands; it has a different exact clock.

## The 3-adic clock in \(\{-7,5,-1\}\)

All three labels reduce to \(-1\bmod3\). In the coordinate \(z=-1+3w\),
\[
\frac{g(z)+1}{3}=-2-w/2+3w^2/4\equiv w+1\bmod3.
\]
A single apparent fixed cell modulo 3 therefore rotates its three children modulo 9. They contain the three rational labels, respectively.

Let \(F=g^3\). If \(a\) is the label in the chosen child, \(d=z-a\ne0\) and \(s=v_3(d)\ge2\), then
\[
v_3(F^m(z)-z)=s+3+v_3(m) \quad (m\ge1).
\]
Here is a replay of the exact calculation. The coefficients of \(d^1,\ldots,d^8\) in \(16384(F(a+d)-(a+d))\) are
\[
\begin{array}{c|rrrrrrrr}
-7&55296&283392&-260736&86928&-14336&1256&-56&1\\
 5&55296&-76032&-32640&4368&3520&584&40&1\\
-1&55296&-20736&-14208&2448&640&-88&-8&1
\end{array}
\]
They follow by expanding \([(z^2-29)^2-464]^2-29\cdot4096-16384z\). The linear coefficient divided by 16384 is \(27/8\). Its valuation \(s+3\) beats all later terms when \(s\ge2\). At \(s=1\) the cubic term can tie it; the mod-9 child, not just mod 3, is essential. The same table gives \(F'(a+d)\equiv1\bmod3\) throughout each child.

For completeness, if an integral 3-adic polynomial \(H\) preserves a child, \(H'\equiv1\bmod3\) there, and \(\Delta=H(x)-x\) has valuation \(e\ge2\), Taylor expansion gives
\[
H^3(x)-x=(1+H'(x)+H'(x)^2)\Delta+O(3^{2e}\mathbb Z_3).
\]
For \(A\equiv1\bmod3\) the sum \(1+A+A^2\) has valuation exactly one. Apply this repeatedly to \(H=F^{3^r}\); a further number of iterates prime to 3 leaves the valuation unchanged by Taylor expansion modulo one more digit. Since \(F\) preserves \(s\), the orbit of any marked \(z\ne a\) has period \(3^r\) modulo \(3^{s+3+r}\) and visits every point of its own residue ball at that precision. This is a genuine forward odometer in the quadratic chart. In contrast, the prior \(189\)-packet odometer is indexed by different predecessors of one landing, not by iterates. The Collatz carry has exact valuation gain at 3; this quadratic carry has exact closeness of return.

## The three cycle labels are the three 2-torsion points of an area-six curve

Use the labels as roots:
\[
E:y^2=(z+7)(z+1)(z-5).
\]
The shift \(t=z+1\) gives \(y^2=t^3-36t\), exactly the congruent-number curve for area 6 of the \((3,4,5)\) triangle. The three labels are its three nonidentity rational 2-torsion points. The cycle permutes them as an order-three element of \(\operatorname{GL}_2(\mathbb F_2)\). This is a point-label action, **not** an automorphism of the elliptic curve. For instance an automorphism of the curve fixing the identity has order dividing 4 here (the \(j=1728\) case), so cannot induce that 3-cycle. The point \((t,y)=(12,36)\) from the same triangle is not torsion: direct counts at the good primes 5 and 11 give 8 and 12, so by prime-to-residue-characteristic injectivity the rational torsion has order dividing 4, and the full 2-torsion already supplies all four points.

The earlier 9–16 square-sum edge gives a *different model* \(E':y^2=x(x+9)(x-16)\), with rational torsion \(C_4\times C_2\). Its generator \(P=(36,180)\) doubles to \((16,0)\); the independent involution \(Q=(0,0)\) is not that double. The first model transports a 3-cycle to the nonidentity 2-torsion labels and a triangle to positive rank. The second transports the triangle to a halving operation. It is useful not to erase the distinction between these curves.

## The octal law, elliptic doubling, and the golden pentagon sign

Under \(u=1+6h\bmod16\), the address operation \(h*j=h+j+6hj\bmod8\) is exactly multiplication in \(U(16)\). Write \(u=3^i(-1)^j\), \(i\bmod4\), \(j\bmod2\). Then
\[
(h*j)\longmapsto (i+i')P+(j+j')Q
\]
defines the group dictionary to \(E'(\mathbb Q)_{\rm tors}\), with labels chosen by \(P,Q\). The whole dyadic address tower is \(U(2^{k+1})=C_{2^{k-1}}\times C_2\) for \(k\ge1\). Mazur's list allows these up to the 16-address level \(k=4\), but not the 32-address level \(k=5\) or higher. In particular the torsion dictionary is a finite model, not a compactification of the unbounded carry.

On the five labels of the golden quintic \(f(X)=X^5-5X^3+5X-3\), choose the origin and send \(u\mapsto(j_0\mapsto 2^i j_0)\). One octal generator is the quarter-turn on the four nonzero labels and the independent involution is forgotten. On these particular dictionaries the same bit \(i\bmod2\) detects all four statements:
- \(u^2=9\bmod16\);
- \((2/u)=-1\) for an odd representative \(u\);
- \([2](iP+jQ)=2P\), equivalently that the elliptic label has order four;
- the transported golden permutation is odd, equivalently it exchanges the two undirected pentagons.

The equality between these tests does not say that an actual rational prime acts in the two models with matched phase. Away from 2 and 5, the actual golden Frobenius has multiplier \(p^3\bmod5\) and sign \((5/p)\), while its dyadic label gives \((2/p)\). **Their signs agree exactly when \((10/p)=1\).** For the full phase, \(p\bmod16\) and \(p\bmod5\) are CRT-independent: for each of the eight unit addresses mod16, all four golden slopes occur in prime progressions. Exact phase matching selects eight of the 32 reduced residue classes modulo 80 and hence one quarter of the primes, not a forced identity. A slope-one affine map also still needs its translation label to distinguish a genuine fixed board from a five-cycle (for instance 211 versus 11).

At the prime 5 the three centers illustrate three local phenomena. The branch-center \(1/5\) has valuation \(-1\); the rational cycle lives in \(\mathbb Z_5\) and attracts locally; and the golden quintic has
\[
f(3+X)=X^5+15X^4+85X^3+225X^2+275X+120.
\]
This is Eisenstein at 5, so its centered roots have valuation \(1/5\) in a ramified extension, not an ordinary root address inside \(\mathbb Z_5\). The missing information at an apparent fixed residue can therefore be a legal-itinerary condition, an internal orbit, or fractional ramification. Their tests and conclusions are not interchangeable.

References: [Poonen on rational preperiodic graphs](https://arxiv.org/abs/math/9512217), [Mazur's rational-torsion theorem](https://www.numdam.org/item/PMIHES_1977__47__33_0/), [PPVW's table](https://jvoight.github.io/articles/bounded-ranks.pdf#page=23).
