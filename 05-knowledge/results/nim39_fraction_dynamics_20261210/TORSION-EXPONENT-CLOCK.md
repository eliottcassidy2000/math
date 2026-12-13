# The Petersen torsion separates the 54 tetrahedral exponent classes

**PROVED.** Put $M_e=78557\,2^e+1$ for $e\ge0$. For the [denominator-27 identity](POLLOCK-TERNARY-DIMENSIONS.md) proving that $M_{18+54j}$ is a sum of five positive tetrahedral numbers, the covered exponent is selected by an actual translation on an elliptic 3-isogeny fiber. All 54 exponent classes have different marked points. The identity applies when doubling to time $e$ on this fiber equals the **square of Frobenius**. This labels its other 53 classes exactly; the existence of positive five-tetrahedron formulas for them is a separate arithmetic question.

## The point already supplied by the Petersen cover

Use the [Picard curve and degree-three cover](PETERSEN-PICARD-CURVE.md). On the rational point $(s,y)=(0,4)$ of $y^3=9s^4+33s^2+64$ the degree-two quotient gives $P=(16,44)$ on $E':Y^2=X^3-2160$. For the isogeny $\phi:E_{80}\to E'$ with $E_{80}:z^2=x^3+80$, the point $R=(-4,4)$ maps to $P$. Indeed the map is $(X,Y)=((x^3+320)/x^2,z(x^3-640)/x^3)$. Thus the **forward** isogeny Kummer class of $P$ and all its multiples vanishes. The pullback cover over this base point is geometrically identified with that isogeny; a scalar twist in the displayed cube-root equation matters over the ground field. For instance at $s=0$ its raw radicand $t-r_+$ is $(1+\sqrt{-15})^3/16$, before the scalar is absorbed. The active cyclic fiber below belongs to the **dual** isogeny.

At the good prime 53 the map $x\mapsto x^3$ is bijective, so $\#E'(\mathbb F_{53})=54$. Direct group addition gives
$$ [3]P=(34,37),\qquad T=[9]P=(0,38),\qquad [27]P=O,\qquad [10]P=(33,49). $$
The point $T$ is a nonzero element of $\ker\widehat\phi$, defined by the two branch marks $(0,\pm12\sqrt{-15})$. The origin and $\pm T$ are its entire kernel. Over $\mathbb F_{53}$ the forward kernel points on $E_{80}$ have ordinates $\pm\sqrt{80}$, a conjugate nonrational pair, so $R$ is the unique rational preimage of $P$. The forward fiber over $P$ decomposes into one rational point and one quadratic pair. The doubling orbit of $P$ has length $\operatorname{ord}_{27}(2)=18$. Thus for $e=3k$ the exact center-integrality condition $2^k\equiv10\pmod{27}$ reads $[2^k]P=(33,49)$.

There is an explicit order-81 point giving the full exponent $e$ in one operation. Over $\mathbb F_{53^3}$ take a root $x$ of $x^3+36x^2-1$ and set
$$ Q=(x,2x^3/(x^3+2)). $$
This comes from solving $\widehat\phi(Q)=R$ using the dual coordinates $((X^3-8640)/(9X^2),Y(X^3+17280)/(27X^3))$. In particular $[3]Q=P$ and $Q$ has order 81. A rational root would make $Q$ rational, which the order-54 base group excludes; the displayed cubic is irreducible. The fiber over $R$ consists of $Q,Q+T,Q-T$. Write $\pi$ for the 53-power Frobenius. The trace-zero relation gives $\pi^2=[-53]$. Frobenius fixes $P$ and $T$, and translates this fiber. Since $-53\equiv28\pmod{81}$ and $[27]Q=T$, we obtain
$$ \pi(Q)=Q-T=[55]Q,\qquad \pi^2(Q)=Q+T=[28]Q. $$
For each $e=r+18j$, $0\le r<18$, reducing $2^{18}=262144\equiv1+27\pmod{81}$ gives
$$ [2^e]Q=[2^r]Q+(-1)^r jT. $$
There are 18 distinct base points after applying $[3]$ and exactly three displacements above each. In particular
$$ e\equiv18\pmod{54}\quad\Longleftrightarrow\quad [2^e]Q=Q+T=\pi^2(Q). $$
This predicate works for any of the three conjugate choices of $Q$. Keeping only the unordered conjugacy class of the output collapses the three exponent siblings $r,r+18,r+36$. Comparing input and output with the same marking distinguishes all three. The sign-reversed tetrahedral identity for $78557\,2^e-1$ at $e=45\bmod54$ likewise has point $-[28]Q$ since $2^{27}=-1\bmod81$.

## Every higher ternary digit occurs on the same reduction

**PROVED.** For every $h\ge3$ one may choose compatible lifts $Q_h$ of order $3^h$ on $E'$, with $Q_3=P$, $[3]Q_{h+1}=Q_h$. They can all be chosen with **exact** field of definition $\mathbb F_{53^{3^{h-3}}}$, which is the minimum possible extension degree for any such point. On these marked lifts doubling gives all $2\cdot3^{h-1}$ invertible multipliers. After forgetting conjugate markings the orbit always has **exactly 18** distinguishable closed points, regardless of $h$.

Indeed on the 3-adic Tate module $\pi^2=-53$. The roots $\pm\alpha$ of $X^2+53$ are distinct modulo three, where $\alpha\equiv1\pmod3$. The integral projectors $(1\pm\pi/\alpha)/2$ split the module into two rank-one summands. Both occur since Frobenius has trace zero. From $(\alpha-1)(\alpha+1)=-54$ we get $v_3(\alpha-1)=3$. The rational order-27 point $P$ lies on the positive summand, and choosing lifts within it proves existence. For $h\ge3$, $\alpha$ generates the entire group of units congruent to 1 modulo 27 in $\mathbb Z/3^h$. Its order is $3^{h-3}$ by the lifting-the-exponent identity. The positive projection of any lift of $P$ is primitive of its required order, which proves the lower bound even without insisting the lift stay on that summand. Since 2 has order $2\cdot3^{h-1}$ modulo $3^h$, its orbit visits all generators, with the stated quotient by Frobenius.

More explicitly, with $\nu=2\log(2^{18})/\log(-53)\in\mathbb Z_3^\times$ one has $[2^{18j}]Q_h=\pi^{\nu j}Q_h$, the latter exponent read modulo $3^{h-3}$. Both logarithms converge and have valuation three. Thus a block of eighteen doublings advances by a generator of the entire missing Frobenius coordinate at every depth. The simple exponent $\nu\equiv2$ holds modulo nine: $v_3(2^{18}+53)=5$. So $[2^{18}]=\pi^2$ holds through modulus $243$ on this line and first fails at $729$. The full logarithmic description continues. The precision tower tests an integer congruence at any specified power of three. A congruence by itself does not supply integral positive centers for another tetrahedral identity.

## Adding the independent obstruction modulo 121

The [two-summand simplex obstruction at eleven](../../../research/simplex_two_leading_digit_split_primes_and_11adic_obstruction_20261213.md) in dimensions $2\cdot11^a$ excludes residues $96,107\bmod121$; [its intersection with the five-tetrahedron family](POLLOCK-TERNARY-DIMENSIONS.md) has two classes modulo $2970$. These have a simultaneous reading on reductions of the **same rational mark**. At the good prime $1451\equiv2\pmod3$, $\#E'(\mathbb F_{1451})=1452$ by the cube bijection. Here
$$ W=[12]P=(1147,1165),\qquad [11]W=(686,1420),\qquad [121]W=O. $$
Thus its doubling orbit has length $\operatorname{ord}_{121}(2)=110$. The joint marked observation $([2^e]Q,[2^e]W)$ has exact period $\operatorname{lcm}(54,110)=2970$ and recovers $e$ within that period. Since $78557\equiv28\bmod121$, the excluded residues $96,107$ arise at multipliers $25,47$, respectively. On the proven tetrahedral class the corresponding pairs are
$$
 (\pi^2 Q,[25]W)\ :\ e=1908\bmod2970,\qquad
 (\pi^2 Q,[47]W)\ :\ e=1638\bmod2970.
$$
A single marked elliptic orbit can thus track the denominator test and the separate simplex obstruction by two good reductions. The sieve over good primes up to 1451 gives 463 and 1451 as the only candidates with $121\mid\#E'(\mathbb F_p)$; at 463 the reduced mark is killed by 44. Likewise 53 is the smallest good prime where this mark has order divisible by 27. These two minimality statements concern the fixed mark and the specified scalar orders.

**FINITE-EXACT.** Run `python3 torsion_exponent_clock.py` here. It checks the cubic extension and both Frobenius actions, the 54 marked classes, the two 2970-class residues, and the two finite prime minima. The higher-precision theorem uses the integral Frobenius decomposition, independently of any finite search.
