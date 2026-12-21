# Wild ternary crossed units: the depth filtration and the uniformizer mark

The [wild ternary conductor calculation](https://github.com/eliottcassidy2000/math/blob/91c949b36b8d16c55e4c71a484c94e65012f229c/research/hadamard-hodge-wild-three-crossed-order-conductor.md) and [relative unit groups](https://github.com/eliottcassidy2000/math/blob/84327eebe586232d395e26ee8ec419c59b0c91d2/research/euclid-hodge-wild-three-relative-unit-return-orders.md) distinguish several local structures. The [independent depth table](https://github.com/eliottcassidy2000/math/blob/9fc5ed3571b89d1904928a4752b758bcb218dd4f/research/gauss-hodge-wild-cubic-filtered-relative-units.md) gives the filtered groups. The main addition here is the exact order distribution of a same-field example where changing only the uniformizer changes its order, together with the exact obstruction to doing so by rational rescaling. The shallow distributions also appear in [Heraclitus's independent census](https://github.com/eliottcassidy2000/math/blob/dfd5e43748dc7c96ed98c5cb506736204d2166a6/research/heraclitus-hodge-wild-three-unit-returns-by-depth.md). In particular at different exponent 3, fixing the field and the entire filtration still does not fix the order of the probe $1+\pi$ if its uniformizer is not fixed.

Let $O$ be the integers in a totally ramified cubic over $\mathbf Q_3$, let $d$ be its different exponent, and let $s=2$ at $d=3,4$ and $s=3$ at $d=5$. The wild crossed order after removing its maximal factor is
$$
R=\{(u,u+3v,u+w):u,v\in\mathbf Z_3,\ w\in J\},
\qquad
J=\{z\in3O:\operatorname{Tr}z\in3^{s+1}\mathbf Z_3\}.
$$
This has ambient order $A=\mathbf Z_3^2\times O$. Write $U_j=1+\pi^jO$. The principal part of $A^\times/R^\times$ is $P=U_1/(1+J)$: divide all three coordinates by the first, and observe that the second principal coordinate is already unrestricted. Residue signs give the independent prime-to-three part $C_2^2$. Write $P_j$ for the image of $U_j$ in $P$.

| Different exponent | Sizes of $P_1,\ldots,P_7$ | Orders among the classes in $P_1\setminus P_2$ |
|---|---|---|
| 3 | 27, 9, 3, 3, 3, 1, 1 | 6 of order 3; 12 of order 9 |
| 4, square discriminant | 27, 9, 3, 3, 1, 1, 1 | 18 of order 3 |
| 4, nonsquare discriminant | 27, 9, 3, 3, 1, 1, 1 | 18 of order 9 |
| 5 | 81, 27, 9, 3, 3, 3, 1 | 54 of order 27 |

## Depth proof

Logarithm and exponential identify $U_j$ with $\pi^jO$ for $j\ge2$: the convergence/isometry bound is $v_\pi>3/(3-1)$. They carry $1+J$ onto $J$. Indeed the nonunital ring $J$ is closed under powers; terms of degree 2 in log and exp have unit denominator. For $d=3,4$, all terms of degree at least 3 have valuation at least 6, so they belong to the conductor $\pi^6O$ or $\pi^5O$. For $d=5$, trace duality gives $\operatorname{Tr}(\pi O)\subset9\mathbf Z_3$. Writing $z=3y\in J$ and reducing $\operatorname{Tr}(y)/3$ modulo 3 then shows $y\in\pi O$; hence $J\subset\pi^4O$. All nonlinear log/exp terms now have valuation at least 8 and lie in the conductor $\pi^7O$. These bounds follow directly from $v_3(n!)\le(n-1)/2$. Both series preserve the relevant closed subset and are mutual inverses there.

For $j\ge3$ the subgroup is an actual trace image:
$$
P_j\cong
\frac{\operatorname{Tr}(\pi^jO)+3^{s+1}\mathbf Z_3}{3^{s+1}\mathbf Z_3},
\qquad
\operatorname{Tr}(\pi^jO)=3^{\lfloor(j+d)/3\rfloor}\mathbf Z_3.
$$
The right equality follows by asking for the largest $m$ such that $\pi^jO\subseteq3^m\mathfrak D^{-1}$. Also $|P_2/P_3|=|P_1/P_2|=3$, since $1+J\subset U_3$. For every $j\ge2$, cubing on the filtered group has image $P_{j+3}$, by multiplication by 3 on the log ideals.

## Shallow mark proof

Every class outside $P_2$ is represented by $1+\pi'$ for some uniformizer $\pi'$; these are the two nonzero cosets modulo $P_2$. All their cubes lie in $P_3$.

* At $d=3$, $P_2^3=P_5=P_3\cong C_3$. Hence on each of the two shallow cosets, cubes are equidistributed in $P_3$, and one third of the marks have order 3.
* At $d=4$, $P_2^3=P_5=1$, so the cube is determined entirely by the initial nonzero residue in $P_1/P_2$. For an Eisenstein polynomial $X^3+aX^2+bX+c$ of $\pi$, the valuation-four case forces $a=3A$ and $c=3C$ with $A,C$ units, and $9\mid b$. The leading discriminant digit is $-AC\bmod3$. Cubing $1+\pi$ corresponds under trace-log to $3\log N(1+\pi)$ modulo 27, with $N(1+\pi)=1-a+b-c$. This trace vanishes exactly when $A+C=0\bmod3$, equivalently when the discriminant is square. Thus every shallow mark has order 3 or every one has order 9, according to that square class.
* At $d=5$, the same discriminant formula implies $9\mid a,b$ and $v_3(c)=1$. Consequently $N(1+\pi)\not\equiv1\pmod9$ for every uniformizer, and the trace of its cubed log has valuation 2. It generates the cyclic order-nine group $P_3$; the original mark has order 27.

## Two markers in the same field

Take $\pi^3-6\pi+3=0$, whose discriminant is $621=3^3\cdot23$. Here $N(1+\pi)=-8\equiv1\pmod9$, so its mark has order 3. The polynomial identity $N(1+t\pi)=1-6t^2-3t^3$ gives $N(1+2\pi)=-47\not\equiv1\pmod9$, so the mark from the uniformizer $2\pi$ has order 9. Both have the same field, conductor, filtered quotient, and underlying crossed coefficient order. The changed datum is only the named mark.

There is also a sharp distinction between changing the uniformizer freely and merely rescaling it by a rational unit. For a fixed uniformizer with Eisenstein coefficients $a=3A,b=3B,c=3C$ at $d=3$, we have $B\not\equiv0\pmod3$. For $t\in\mathbf Z_3^\times$,
$
\frac{N(1+t\pi)-1}{3}\equiv B-(A+C)t\pmod3.
$
Thus rational rescaling gives an order-three mark in exactly one of the two unit classes of $t$ modulo 3 if $A+C\not\equiv0\pmod3$, and in neither class otherwise. Both behaviors even occur in the field above. For the new uniformizer $\pi'=\pi+\pi^2$, the new coefficient $A'$ is $-\operatorname{Tr}(\pi')/3=-4$ and $C'\equiv1\pmod3$ by multiplicativity of the norm. So every rational rescaling of $\pi'$ gives order 9, although rescaling $\pi$ itself gives both orders.

As finite checks, reducing in $O/27O$ and taking cosets of $1+J$ reproduces all rows using
$X^3-6X+3$, $X^3-3X^2+3$, $X^3+3X^2-27X+3$, and $X^3-9X-3$.
Their discriminants are 621, 81, 80352, and 2673. The finite reduction is exact here because $27O\subset J$. This is a statement about the coefficient order, not a verification of an integral algebraic cycle image.
