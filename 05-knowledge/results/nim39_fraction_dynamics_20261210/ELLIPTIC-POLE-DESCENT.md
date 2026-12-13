# The elliptic pole descent, its nodal model and its second generation

## Why the first five prime records stop at 19

**PROVED.** Fix an oriented smooth real Weierstrass elliptic curve and its cyclic subgroup of odd order $n\ge3$. Use the first positive step as generator. For all translation-invariant tournament signs on this marked group with equal weight, the lower median least pole order is
$$
 F(n)=3+2\left\lfloor\frac{n-3}{4}\right\rfloor.
$$
Here poles are allowed only at the origin, and the realizing rational function must be odd. Indeed there are $(n-1)/2$ independent signs on the positive real sheet. Up to reversing all arrows, they are equivalently the $L=(n-3)/2$ binary choices of whether each consecutive pair of signs changes. The [pole interpolation theorem](ELLIPTIC-ODD-TOURNAMENTS.md) gives order $3+2s$ when $s$ such choices are changes. Hence the distribution of $s$ is $\operatorname{Bin}(L,1/2)$, its lower median is $\lfloor L/2\rfloor$, and the mean pole is $(n+3)/2$. For $n\equiv1\pmod4$ the two middle attainable poles are equidistant from that mean. Choosing the lower median sends 5 to 3; choosing the upper one fixes 5.

On the coordinate $L$, the operation is exactly binary right shift $L\mapsto\lfloor L/2\rfloor$. Its first hitting time of 3 is zero at 3 and $1+\lfloor\log_2 L\rfloor$ otherwise. The least order of hitting time $k\ge1$ is $3+2^k$. Thus the consecutive **least-order depth records** begin $3,5,7,11,19,35,67$. Exactly their initial five are prime, because $35=5\cdot7$. This selects the polygon sizes from the repository's [Platonic comparison](TOURNAMENT-SPECTRUM.md) by a second extremal predicate. Primality recurs at 67. The theorem counts all marked cyclic orientations; an individual orientation can take any odd pole order from 3 up to $n$.

## An actual child tournament and its mean size

**PROVED.** For an unordered marked pair $u,v$ of any tournament $T$, form the induced subtournament on
$$ B_T(u,v)=\{u,v\}\cup\{z\notin\{u,v\}:z\text{ beats exactly one of }u,v\}.$$
If $T$ is regular and their arc lies in $a$ directed triangles, then $|B_T(u,v)|=2a+1$. In fact if $u\to v$, the cyclic closing vertices contribute $a$, and the paths $u\to z\to v$ contribute $a-1$ by equality of endpoint outdegrees. Thus on a marked generator of a cyclic tournament this is precisely the [least odd elliptic pole order](ELLIPTIC-MOORE-COVERS.md#one-arc-measures-the-least-pole-order-of-the-whole-odd-function). Every regular tournament on $n$ vertices, cyclic or otherwise, maximizes the mean child size over all tournaments of that odd order. For any order $n\ge2$ the exact formula is
$$
\frac{1}{\binom n2}\sum_{\{u,v\}} |B_T(u,v)|=\frac{n+3}{2}-\frac{1}{\binom n2}\sum_z\left(d_z-\frac{n-1}{2}\right)^2.
$$
Each $z$ distinguishes precisely $d_z(n-1-d_z)$ pairs, giving the variance correction directly. Keeping the same pair is idempotent on every tournament, since every retained third vertex already distinguishes it. Following an actual path of descending child sizes requires a rule for choosing a new pair. An elliptic isogeny sends cyclic torsion to a subgroup of order dividing its input order; in particular it cannot map an order-19 subgroup onto an order-11 subgroup.

## The nonsplit nodal fiber produces the child, and smooth fibers measure the scores

**PROVED.** Let $q\equiv3\pmod4$ be an odd prime power. In the Paley tournament on the additive group of $\mathbb F_q$ orient $i\to j$ when the quadratic character $\chi(j-i)=1$. All marked unordered pairs are equivalent under translations and multiplication by squares. For the pair $0,1$ the underlying child is
$$
 B=\{0,1\}\cup\{t:\chi(t(t-1))=-1\},\qquad b=|B|=(q+3)/2.
$$
There is a literal elliptic degeneration giving this set. In the singular fiber $Y^2=X^2(X-1)$ of the Legendre family, a line of slope $s=Y/X$ through the node gives $X=1+s^2$, $Y=s(1+s^2)$. The two slopes above the node solve $s^2=-1$ and lie outside the field. Hence every rational slope and the point at infinity give a smooth rational point, $q+1$ points in total. The map $t=1/X=1/(1+s^2)$, with $s=\infty$ sent to zero, has image exactly $B$. For $t\ne0,1$, the condition on $t$ is equivalent to $(1-t)/t$ being a nonzero square. The involution $s\mapsto-s$ is Weierstrass inversion, fixing $s=0,\infty$. Its orbit count is $(q+1+2)/2$. This is a quotient of the smooth locus of a nodal curve, and supplies an actual two-to-one map with two exceptional fibers. Only for prime $q$ is the additive Paley group here cyclic, so the earlier real pole interpretation has that extra hypothesis.

For each interior $t\in B\setminus\{0,1\}$ let $E_t:Y^2=X(X-1)(X-t)$ be the smooth Legendre curve and $a_q(t)=q+1-\#E_t(\mathbb F_q)$. The inherited outdegrees on $B$ obey
$$ d_B(t)-\frac{b-1}{2}=\frac{a_q(t)}4 \quad(t\ne0,1),\qquad d_B(0)=d_B(1)=(b-1)/2.$$
Indeed $2\mathbf1_B(x)=1-\chi(x(x-1))+\mathbf1_{x=0}+\mathbf1_{x=1}$. Multiply by $\chi(x-t)$ and sum over $x$. The first term vanishes, the second is $a_q(t)$, and the two endpoint characters cancel on each interior child. At $t=0,1$, summing directly gives zero signed degree. Equivalently the endpoint values of the negative cubic character sum are $-1,+1$, respectively, and cancel their endpoint corrections. Reflection $t\mapsto1-t$ reverses all games on $B$, pairing opposite score deviations. The **exact mean size at the next generation** after this particular child is
$$
 \frac{b+3}{2}-\frac{\sum_{t\in B\setminus\{0,1\}}a_q(t)^2}{16\binom b2}.
$$

**PROVED.** Every such Paley child for $q>3$ has strictly positive score variance. Thus the inherited tournament cannot be a fresh Paley tournament of the child order. At $q=3$ the entire directed triangle is retained, and is regular.

**Exact second moment and uniform deficit.** Let $A$ be all parameters other than $0,1$, and $C$ those for which $0,1,t$ form a directed cycle. Then
$$
 \sum_{t\in B\setminus\{0,1\}}a_q(t)^2=\frac{(q-3)(q+1)}3+\frac23\sum_{t\in C}a_q(t)^2.
$$
In particular the mean grandchild order is at least $(q-3)/[6(q+3)]$ below $(b+3)/2$. This proves the strictness for $q>3$. Equality in the deficit bound holds precisely when every cyclic-root parameter has trace zero, as at $q=11$.

For the identity use the six Legendre parameter transformations generated by $t\mapsto1-t$ and $t\mapsto1/t$. They preserve squared traces by the changes of variable $x\mapsto1-x$ and $x\mapsto tx$, up to a quadratic twist. Put $u=\chi(t),v=\chi(1-t),w=-uv$. The generators interchange $u,v$ and $v,w$ respectively, so averaging over the six transformations permutes these three signs uniformly, including at parameters with nontrivial stabilizer. Membership in the interior of $B$ means $u=v$. If $0,1,t$ form a directed cycle, then $u=v=w=-1$ and every transformation satisfies this test. Otherwise the three signs are two positive and one negative, and exactly one third of the permutations satisfy it. Hence the left side is one third of the total squared trace on $A$ plus two thirds of the total on $C$. To compute the first total, write $w_x=\chi(x(x-1))$. Quadratic character orthogonality gives $\sum_t\chi((x-t)(y-t))=q-1$ for $x=y$ and $-1$ otherwise (for $x\ne y$ substitute $(t-x)/(t-y)$). Thus the squared character sums over all parameters add to $q\sum w_x^2-(\sum w_x)^2=q(q-2)-1$. At each of $0,1$ the square is one, leaving $(q-3)(q+1)$ on $A$. This proof ties the correction term directly to the [tournament type of three elliptic roots](ELLIPTIC-ODD-TOURNAMENTS.md).

**The second-generation observable is a weight-four Hecke trace.** Write $q=p^r$ and $g(z)=\eta(2z)^4\eta(4z)^4=\sum_{n\ge1}c(n)e^{2\pi inz}$. Define $t_q=\alpha_p^r+\beta_p^r$ for the roots of $X^2-c(p)X+p^3$. The cited twisted Legendre moment is $\sum_{t\in A}\chi(t)a_q(t)^2=-t_q-q-1$. By the same three-sign permutation, membership of $B$ is $(1-w)/2$ and the $w$-weighted moment equals the $u=\chi(t)$ weighted moment. Thus, if $\Delta_q$ denotes the deficit of the mean grandchild order below $(b+3)/2$, then
$$
 \sum_{t\in B\setminus\{0,1\}}a_q(t)^2=\frac{(q-2)(q+1)+t_q}{2},\qquad
 \Delta_q=\frac{(q-2)(q+1)+t_q}{4(q+1)(q+3)}.
$$
Consequently the mean over all grandchildren of one marked pair recovers $t_q$ exactly from $q$. The bound $|t_q|\le2q^{3/2}$ gives $\Delta_q=1/4+O(q^{-1/2})$. The modular coefficients at the successive prime orders $19,11,7,3$ are $44,-44,24,-4$. At $q=27$ the Frobenius trace is $260$ by the power recurrence. The very same $t_q$ determines the repository's signed Paley octahedron observable $-q(q^2-1)t_q$ and the correction to the finite-field Richelot splitting counts. These are exact transfers through a common scalar. The trace evaluation at primes is due to Ahlgren and Ono; the prime-power formula is Dang's Theorem 3.9. [Dang, *Splitting types of Richelot isogenies over finite fields and a newform of weight four*](https://arxiv.org/html/2611.27775v1#S3.SS6) · [Paley octahedron, Hecke and Richelot](../wang_hadamard_permanent_orbit_compression_20261210/PALEY-OCTAHEDRON-HECKE-AND-RICHELOT.md)

**How many ordinary child vertices are forced?** Put $m=(q-1)/2$ and let $p$ be the characteristic. Euler's criterion applied to the cubic character sum gives
$$ a_q(t)\equiv (-1)^m H_m(t)\pmod p,\qquad H_m(t)=\sum_{j=0}^m\binom mj^2t^j.$$
Here the equality is in $\mathbb F_q$ after reduction. Only the coefficient of $X^{q-1}$ contributes to the power sum of $[X(X-1)(X-t)]^m$, giving the displayed coefficients. When $q=p^r>p$ the base-$p$ digits of $m$ are all $h=(p-1)/2$. The binomial expansion in characteristic $p$ therefore gives $H_m(t)=\prod_{i=0}^{r-1}H_h(t)^{p^i}$. It has at most $h$ distinct roots. At least $(q-p)/2$ interior vertices thus have nonzero trace. [The Hasse invariant of the Legendre family](https://math.bu.edu/people/jsweinst/AWS/Files/KatzMazurArithmeticModuli.pdf)

For $q=p\ge7$, center $y=2t-1$ and use the monic polynomial $u(y)=2^{-m}U_m(y)$, with $U_m$ the Chebyshev polynomial of the second kind. Its $m$ distinct roots are exactly the centered interior child values. Indeed $y=(z+z^{-1})/2$ with $z\ne\pm1$ in the norm-one subgroup of $\mathbb F_{p^2}^*$ precisely when $y^2-1$ is a nonsquare. Then $z^{2(m+1)}=1$ and $U_m(y)=(z^{m+1}-z^{-(m+1)})/(z-z^{-1})=0$. All traces vanishing would make the two monic degree-$m$ polynomials $u(y)$ and $2^m H_m((1+y)/2)$ equal. Compare their coefficients of $y^{m-2}$. The Chebyshev recurrence gives $-(m-1)/4$. The three leading binomial terms of the other polynomial give
$$ \binom m2+2m^2(m-1)+4\binom m2^2=m(m-1)/4\pmod p,$$
since $m=-1/2$ in the field. Their difference is $(m-1)(m+1)/4=-3/16\ne0$. This proves a nonzero trace exists, and reflection pairs it with its negative. [Chebyshev parameterization](https://dlmf.nist.gov/18.5)

## What survives on nineteen vertices

**FINITE-EXACT.** In Paley$(19)$ the pair $0,1$ retains $0,1,2,4,8,9,10,11,12,16,18$. The nine interior traces, in this order after omitting $0,1$, are $0,4,-8,-4,0,4,8,-4,0$. The deficit of the mean grandchild order below 7 is $12/55$. Among the 55 pairs in this eleven-vertex child, the counts at grandchild orders $5,6,7,8,11$ are respectively $6,16,20,12,1$.

There is nevertheless an induced descent with sizes $19,11,7,5,3$. Mark $\{0,1\}$, then $\{0,2\}$, $\{0,4\}$, $\{2,4\}$. The last three retained sets are $\{0,1,2,4,8,16,18\}$, $\{0,2,4,8,16\}$, and the directed triangle $\{0,2,4\}$. After fixing the first pair, all choices of successive unordered marked pairs passing through these sizes yield 282 paths ending in a cycle and 52 ending in a transitive triple, counting paths with multiplicity when marks differ. The same numeric descent therefore admits both final orientations. The median extremum, the nodal quotient and the induced path specify different operations; each has a stated sample space and a separate equality test.

Reproduce the pole census, finite-field identities and marked paths with `python3 elliptic_pole_descent.py` from this directory.
