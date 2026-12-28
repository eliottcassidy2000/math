# Changing both the last binary word and the exterior at fixed V

**PROVED with FINITE-EXACT inputs.** Consider the selected arithmetic
partners of the [two-bracket construction](torus-exterior-address.md#6-one-more-polynomial-modulus-inside-the-old-gap).
Even **after** specifying a joint binary address at five and thirteen,
almost every partner has a large first-register error on every board
in a larger family. It permits an arbitrary tagged core followed by
singletons. The core, its order, the final singleton count and tags,
and the total two-cover factor may all change together. The only size
conditions are on three parameters of the new core. There is also a
version for the [nested construction](torus-changing-tail.md).

**OPEN.** This is an upper bound on the fraction of partners admitting
a close board. An exceptional single partner can suffice. The estimate
does not bound that fraction away from zero or rule out exact hits
in an unbounded family of exteriors.

The [previous suffix obstruction](torus-exterior-grid.md#3-replacing-the-entire-wrapped-run)
used either a fixed far suffix or a fixed total two-cover factor.
Here the surviving information is the odd part of the *new core*
factor and the power of two dividing the *old target progression*.
Those control which low bits of the new suffix can actually move.
The proof uses only ordinal register identities.

## A bound on a whole progression

Use the attachment with
$b'=29g_{\rm full}+62P_{\rm full}-13E_{\rm full}$ and
$V=49f_{\rm full}+13(g_{\rm full}+Q_{\rm full})$.
Let $V_n=V_0+n\Delta$ with $\Delta>0$ divisible by 13, $0\le n<N$,
all $V_n\asymp Z$. Set $T_0=2^{v_2(\Delta)}$. Write $y_n=b_n/V_n$
and suppose

$$
 |y_n-y_j|\le\frac{R|n-j|}{T_0 N},\qquad R\ge1.
$$

Count an index if there is **any** tagged core $Y$ followed by any
$s$ tagged singletons, giving exactly $V_n$ and $|b'-b_n|\le E$.
Write $f=f_Y=2^q A$ with $A$ odd and $g=g_Y$. Require only

$$
                 A,\ g,\ f/T_0\le X,\qquad X\ge1.
$$

Let $B$ be a power of two with $BT_0X=o(Z)$, and $E\ge0$.
The fraction of indices counted is

$$
 \ll X^2\log(2Z)
 \left(
 \frac{T_0 X(E+T_0 X\log(2Z))}{Z}
 +\frac{R X^2 B}{N}+\frac{X}{B}+\frac{X B}{N}
 \right).                                                     \tag{1}
$$

In particular this bound does not pay for arbitrary choices of
$P_Y,Q_Y,S_Y,T_Y,E_Y$. It simultaneously tests all such choices
for given $f,g$.

**Proof.** For fixed $f,g,s$, put $S=2^s$ and write $z$ for the
complementary-end mask of the suffix. The free register gives

$$
 V_n=49fS+13(fz+g+Q_Y),\qquad
 z_n=\left\lfloor\frac{V_n-49fS-13}{13f}\right\rfloor .
$$

Since $1\le g+Q_Y\le f$, any hit has $z=z_n$. Subtracting 13
before taking the floor handles the endpoint $g+Q_Y=f$.
Also $49fS<V_n\le62fS$, so there are only $O(1)$ possible
suffix lengths for each $f$. The number of triples $f,g,s$ is
$O(X^2\log(2Z))$.

Let $t_s(z)=(2^s-1-\operatorname{rev}_s(z))/2^s$ with the argument
reduced modulo $2^s$ to define it even for inadmissible indices.
The [ordinal slope estimate](torus-exterior-grid.md#3-replacing-the-entire-wrapped-run)
gives

$$
 b'=(P_Y+g t_s(z))\,V_n/f+O(f\log(2Z)).
$$

Indeed the defect $\mathcal D=P-E_*-PQ/f$ of the core is at most
$3f$ in absolute value. Each appended singleton changes it by
$O(g)$, by the composition formula for $\mathcal D$. Thus
$b'-(P_{\rm full}/f_{\rm full})V_n=
29g-13gP_{\rm full}/f_{\rm full}+13\mathcal D_{\rm full}$
has the stated bound. In particular any close index satisfies

$$
 \|f y_n-g t_s(z_n)\|
 \ll f(E+f\log(2Z))/Z,
$$

where $\|\cdot\|$ denotes distance to an integer.

Put $q_0=v_2(\Delta)$,
$h=\max(0,q_0-q)$ and $H=A\,2^{\max(0,q-q_0)}=\max(A,f/T_0)$.
We have $2^h f=T_0 H$. Along indices in a single class modulo
$H$, the increment of the mask for one step $n\mapsto n+H$ is

$$
 \frac{\Delta H}{13f}=2^h\frac{\Delta}{13 T_0}.
$$

The quotient on the right is odd. In particular the first $h$
bits are fixed. There are enough remaining bits since
$2^{s-h}\asymp Z/(T_0H)\gg B$.
Write $z_n=r+2^h u_n$ with $0\le r<2^h$. The identity
$2^h t_s(z_n)=2^h-1-\operatorname{rev}_h(r)+t_{s-h}(u_n)$
removes those fixed bits, including the case $h=0$.
Multiplying the necessary condition by $2^h$ gives

$$
 \|T_0 H y_n-g t_{s-h}(u_n)\|
 \ll T_0 X(E+T_0 X\log(2Z))/Z .
$$

Within $B$ consecutive terms of this class the first term varies
by at most $R H^2 B/N$. The odd step of $u_n$ makes the second
reading $t_{s-h}(u_n)$ visit each half-open interval of length
$1/B$ once before multiplication by $g$. For fixed $x$ the set
$\{0\le t<1:\|g t-x\|\le\eta\}$ has length at most $2\eta$ and
at most $g+1$ components. This gives the first three terms of
(1). The incomplete blocks together have fewer than $HB$ terms.
Summing the bounds over the triples proves (1).


## After prescribing the common address

In [§6 of the two-bracket result](torus-exterior-address.md#6-one-more-polynomial-modulus-inside-the-old-gap)
fix the prime, left port, lift, binary cell, chosen switch string
of length $j_0$, and admissible prefixes $q,w$ with the indicated
residues. Take **all** terms of its final CRT progression in the
specified interval. For all but an $O(p^{-.16\epsilon})$ fraction
of these partners every new body as above with

$$
 X=p^{.18\epsilon}
 \quad\text{satisfies}\quad |b'-b|>p^{1/2+.25\epsilon}.
$$

Both original cores before their last singleton strings satisfy
the three constraints. For the matched residue the normalized
error therefore satisfies $|e|>p^{1/2+.2\epsilon}$ eventually
throughout this family, much larger than $65^{j_0}\le p^{\epsilon/96}$.
This applies in particular to every word giving the prescribed
divisibility $65^{j_0}\mid e$.

To verify the exponents, write $T',D',D$ as in that construction.
The progression step has power-of-two part
$T_0=T'2^{v_2(D')}$ since $a,K_p,13,17,65$ are odd.
The number of terms before the extra congruence is
$\gg p^{1.8\epsilon}$, and the loss from imposing that congruence
is at most a factor $p^{\epsilon/96}$ up to an endpoint. Thus
$N\ge p^{1.78\epsilon}$ eventually. Moreover

$$
 2^{v_2(D')}\le p^{.04\epsilon},\qquad T_0\le p^{\delta-.96\epsilon}.
$$

Indeed $D'=F L^r976^n272^u(37/34)^v f_*^d$ and
$(14/\log_2 L+4/\log_2 976)/32<.035$.
Here $d\le1023$, $t$ is large and even and
$f_*=4\cdot2^t+2(3^t-1)$ has $v_2(f_*)=3+v_2(t)$.
For the last identity factor $3^t-1$ repeatedly at even exponents.
At the odd part $t_0$ of $t$, $3^{t_0}-1$ has valuation one and
$3^{t_0}+1$ has valuation two. Each later plus factor has valuation
one. Thus the extra valuation is $O(\log\log p)$.
Both cores meet the bounds because $D,D'\ll p^{.17\epsilon}$,
$g_X\le D$, $g_{X'}\le D'$, and $T\le T'\le T_0$.

The formula $y=(p/V-2c)/a$ and the interval of length
$O(Z/T')$ give $R\ll p^{.04\epsilon}$.
Take $B\asymp p^{.72\epsilon}$ dyadic, $E=p^{1/2+.25\epsilon}$.
The four terms in (1) after including $X^2$, before the logarithm,
are bounded by the powers of $p^\epsilon$ with exponents
$-.17,-.30,-.18,-.52$, respectively.
This proves the claimed fraction. The bound is uniform over the
initial choices, so holds also on their disjoint union.

## An arbitrary number of nested replacements

Use the [nested proof](torus-changing-tail.md#controlling-the-simultaneous-mesh)
with $t=\sqrt{\log p}$. In choosing its constant $C$, enlarge it
so that the earlier safe bounds for $\log N_i$ and $\log(23^k)$
are each at most $Ct/20$ for every $i\le k$. As there, take
$H_k\le p^\delta \exp(-2Ct)$. Put $U=\exp(Ct)$. Fix a left port,
lift and all prefix choices, keeping all $N$ admissible terms
in the final $V$ progression. For all but an $O(U^{-1/2})$
fraction of partners, every new body with $X=U^{1/10}$
satisfies

$$
                     |b'-b|>p^{1/2}U .
$$

Indeed $N\ge U^3$ and $T_0$ is the dyadic part of $M_k$.
Thus $H_k/37^k\le T_0\le H_k N_k\le p^\delta U^{-1.95}$.
The final interval has length $O(Z23^k/H_k)$, so we may take
$R\ll U^{.1}$. Every earlier core before the suffix has
$f_i=H_i N_i\le 37^k T_0 N_i\le T_0 U^{.1}$. Its odd part is at most $37^i N_i$
because
$H_i=T(296\cdot 2^\ell)^i$ has odd part $37^i$. This last factor is
$\le U^{.05}$ eventually since $k=\lfloor t/\log t\rfloor$.
Also $g_i\le23^i N_i\le U^{.1}$. Thus all the original cores
qualify. Apply (1) with $B\asymp U$ dyadic and $E=p^{1/2}U$.
The four terms after including $X^2$ are respectively
$O(U^{-.65}),O(U^{-1.5}),O(U^{-.7}),O(U^{-.7})$ or smaller.
The logarithm is $U^{o(1)}$. The allowed fraction is small even
if a further odd congruence of index at most $U^{.1}$ is imposed
on the original progression, by discarding up to that factor.

This lower bound is on the same exponent scale as the nested
construction's $p^{1/2+o(1)}$ upper bound. The estimate leaves
open exceptional progressions of short relative length and
exteriors with larger $g$, odd part, or core factor. It is
insensitive to the orientations of the new core beyond the
register identities and to any bound on the number of flips.

## Reproduction

Run `python3 -B 04-computation/experiments/torus_moving_suffix.py`.
The [replay](../04-computation/experiments/torus_moving_suffix.py)
checks the moving mask, both relative dyadic orders, the necessity
of the odd factor in the thinning, the dyadic partition, explicit
scale budgets, and hostile controls using register arithmetic.
Compare the [output](../04-computation/experiments/torus_moving_suffix.txt).
