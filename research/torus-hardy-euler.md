# Exact Gaussian sieves by inversion at neighboring shared scales

**PROVED reduction.** The positive signed excess can be tested using
**exactly** squarefree common divisors of two Gaussian points, or
**unit** common divisors of four Gaussian points. One of boundedly
many smaller shared scales suffices along a sequence carrying any
positive exponent. The bound on their number may depend on that
exponent. Each test uses the natural shell width at its own scale.
The desired subpower bound for the excess remains **OPEN**.

This uses the distinction between a local factor and an ordered
product of factors, inspired by the [componentwise tensor decomposition
in constantterm/gln](https://github.com/constantterm/gln/blob/main/Results/Clauses/LFunctions/RankinSelberg/RiemannHypothesis.lean#L219-L245).
We compute the relevant Euler inverse ourselves.
No conjecture about automorphic representations is used.

## The two tests

Use the grid $t_j=(\delta j)^{2/3}$, $x_j=t_j^2$,
$R=t_J$, $I=(J,2J]$ on the integers for dyadic $J$ and the
[adaptive shared returns and exceptional roots](torus-hardy-exceptions.md)
$B\subset D\subset I$. Write $Y(x)=x^{-1/4}LP(x)$,
$Y_j=Y(x_j)$. Use the
[compact shell weights](torus-hardy-primitive.md#a-compact-shell-observable)
$a_{x,h}$ and $S(x,h)$ there.

Take $(k,d)=(2,2)$ or $(4,1)$. For $x=r^2$ let $H(x)$ be
$$
 r^{-k/2}\sum_{z_1,\ldots,z_k}\prod_{i=1}^k a_{x,r}(|z_i|^2),
$$
over ordered nonzero Gaussian integers with no Gaussian prime
$\pi$ such that $\pi^d$ divides **all** $z_i$. Exclude also all
tuples containing a forbidden pair of norm labels. As in
[the pair test](torus-hardy-pairs.md#what-is-being-compared),
the symmetric forbidden graph includes all loops and may have
degree at most $r^{o(1)}(1+|Y(x)|)^{2-\kappa}$ for a fixed
$0<\kappa<2$. This can include the dilation contacts. For
$k=2$ this imposes the earlier common-square-root cutoff **one**.
For $k=4$ this requires Gaussian primitivity of the whole tuple,
not of each pair.

For $a\ge1$ let $j[a]$ index a nearest adaptive shared return
to $t_j/a^{d/2}$, using the union of all dyadic blocks and a
fixed convention for ties. Define
$$
 Z_j=\max_{1\le a\le\log R}\big[H(x_{j[a]})\big]_+^{1/k}
 \qquad (j\in D).
$$
Only $a$ that are norms of nonzero Gaussian ideals are needed.
The auxiliary site need not itself be exceptional. Its relation
to the original exceptional root is retained.

For each fixed $k\le p\le\infty$, in the notation of
[the earlier exponent identity](torus-hardy-pairs.md#moment-and-count-theorems),
$$
  \boxed{\alpha_p(Y,I)=\alpha_p(\mathbf1_B Z,D)=\alpha_p(Z,D).}       \tag{1}
$$
In particular Hardy is equivalent to
$$
       \#\{j\in B: Z_j>R^\epsilon\}\le R^\epsilon
                 \quad\text{eventually for every }\epsilon>0.        \tag{2}
$$
If Hardy fails, for some $\eta>0$ and some **fixed** $a$
there are arbitrarily late blocks with at least $R^{\eta-o(1)}$
exceptional roots $j$ satisfying both
$|Y_j|\ge R^\eta$ and $H(x_{j[a]})\ge R^{k\eta}$.

## Why the order drops from six to four

Use $H_0$ for the same sum with just the Gaussian sieve, permitting
all label contacts. Ideal inclusion-exclusion gives
$$
 H_0(x)=\sum_{\mathfrak b}\frac{\mu_G(\mathfrak b)}{b}
                    T_b(x)^k,\qquad b=N\mathfrak b,\qquad
 T_b(x)=(r/b^{d/2})^{-1/2}S(x/b^d,r/b^d).                            \tag{3}
$$
Multiplication by a generator of $\mathfrak b^d$ accounts for
the rescaled shell. The normalization factor is $b^{-kd/4}=1/b$.
In particular every multiplicity is computed from the original
shell integers by the product of $r_2(n_i/b^d)$ with Möbius
weights. Terms with $b\gg r^{2/d}$ vanish.

The harmonic weight in (3) need not give a strict contraction
at one site. Instead multiply it by the truncated inverse,
the sum of dilations through norm $A$ with weights $1/a$.
The Euler identity behind the cancellation is, for each prime
ideal of norm $q$,
$$
              (1-X/q)\sum_{j\ge0} X^j/q^j=1.
$$
The inverse restores the central reading exactly through norm $A$
for pure dilations of $Y^k$. The first mean controls the change
to the actual shell widths. At a block setting a power record,
the remaining harmonic tail becomes summable. This is the role
of a positive putative exponent in the proof.

## Uniform norm estimates

Fix $p\ge k$ and write $A_J=1+\|Y\|_{p,I}$ and
$\alpha=\alpha_p(Y,I)$, with normalized norms.
Map every $i\in I$ to a nearest $j(i)\in D$ in that block.
Use $x'=x_{j(i)[a]}$ for $1\le a\le\log R$.
Its radius is $t_i/a^{d/2}+O(R^{-1/2+o(1)})$ by the shared
window property. Put $u=R/(ab)^{d/2}$. Uniformly in $a,b$
with nonempty shells,
$$
 \|T_b(x')\|_{p,I}
     \ll_{p,\tau} \max_{t_{J'}\asymp u} A_{J'}+O_\tau(R^\tau)
                           \quad(\tau>0).                            \tag{4}
$$
Use just a constant for the maximum at bounded $u$.
The same estimate applies to $Y(x')$ with $b=1$.

Here is a justification that avoids any density loss on the right.
In the central term and each averaging term of $T_b$, the radii
differ by $O(R^{-1/2+o(1)})$ from the smooth image
$$
   i\longmapsto \sqrt{v_i^2+zv_i}/b^{d/2},\qquad
              v_i=t_i/a^{d/2},\quad -1\le z\le1.
$$
The resulting error in $Y$ is $O_\tau(R^\tau)$ by shell counting,
since $u$ is bounded below and the displacements are at most
$u^{-1/2}R^{o(1)}$. For large $u$ the smooth image has consecutive
gaps comparable to $u^{-1/2}(ab)^{-3d/4}$. Mapping it to nearest
sites on the **full** grid there costs multiplicity
$O((ab)^{3d/4})$, canceled by the ratio of the block sizes.
All changes of normalization are bounded. Apply the triangle
inequality to the average, exactly as for
[the dilated terms](torus-hardy-pairs.md#transferring-all-untrimmed-moment-exponents).
Bounded $u$ only uses bounded disk counts.

It follows from (4) that $\|T_b(x')\|_{p,I}\ll_\tau R^{\alpha+\tau}$
for all $b$. The number of ideals of norm $b$ is at most $\tau(b)$,
the divisor count. The harmonic sum in (3) costs $R^{o(1)}$.
Consequently $\|H_0(x')\|_{p/k,I}\ll R^{k\alpha+o(1)}$.

If $\alpha>0$, choose $0<\beta<\alpha$ and consider dyadic blocks
setting records for $A_J/R^\beta$. On these blocks
$$
             \|T_b(x')\|_{p,I}\ll_{p,\beta} A_J (ab)^{-d\beta/2}
                         \qquad(ab>C_0),                            \tag{5}
$$
for an absolute large $C_0$. Indeed the comparison blocks in (4)
are earlier. For the additive error when $u$ is small, the above
proof can be sharpened as follows. The displacement before rounding
to the full grid at scale $u$ is actually
$O(R^{-1/2+o(1)}b^{-d/2})$. At $ab>C_0$, compare this with
$u^{-1/2}$, their ratio bounded by
$R^{o(1)}(ab)^{-d/4}b^{-d/2}$. If $u\le R^{1/2}$ this ratio is
$o(1)$, and the error is $O_\tau(u^\tau)$ for large $u$.
If $u>R^{1/2}$ use $O_\tau(R^\tau)$ with $\tau<\beta/2$.
These estimates and $A_J\ge R^\beta$ give (5).
For $ab\le C_0$ fixed we also have $\|T_b(x')\|_{p,I}\ll A_J$
along these records. Indeed the unaveraged arguments are at
or below the original radius up to the mesh error. The first
mean replaces the shell by the unaveraged reading up to $O(1)$
for bounded $b$. Mapping down to full grids uses only the current
and earlier blocks, taking a site at or below the target argument.

## Cost of forbidden contacts

We claim that the preceding upper bound survives for $H$, and
that for fixed $a$ on the record blocks
$$
             \|H(x')-H_0(x')\|_{p/k,I}=o(A_J^k).                    \tag{6}
$$
Write $r'=\sqrt{x'}$, $\Delta=\max(1,\text{degree})$.
For $k=2$ use
[the pair deletion bound](torus-hardy-pairs.md#integer-evaluation-and-the-critical-divisor-sum)
$R^{o(1)}\Delta$, valid also at cutoff one.

For $k=4,d=1$ expand avoidance by inclusion-exclusion on the
six edges. For an ideal of norm $b\le r'$, each nontrivial connected
component of size $l$ in a product of edge restrictions costs at
most $R^{o(1)}(r'/b)\Delta^{l-1}$. Indeed pick a first label in
the rescaled bands, then use a spanning tree and subpower shell
multiplicities. Singletons retain their signed sums
$(r'/\sqrt b)^{1/2} T_b(x')$. After division by $(r')^2$,
the nontrivial partitions $(2,1,1),(2,2),(3,1),(4)$ cost in total
at most $R^{o(1)}$ times
$$
   \Delta |T_b|^2 b^{-3/2}
    +\Delta^2 b^{-2}
    +(r')^{-1/2}\Delta^2 |T_b| b^{-5/4}
    +(r')^{-1}\Delta^3 b^{-1}.
$$
The elementary disk bound $Y(x')=O(\sqrt{r'})$ follows by
unit-square area comparison. Thus $\Delta\le
R^{o(1)}(1+|Y(x')|)^{2-\kappa}$ permits replacing the last
two terms by
$R^{o(1)}b^{-1}[(1+|Y(x')|)^{3-\kappa}|T_b|+
(1+|Y(x')|)^{4-\kappa}]$. For $b>r'$ there are $O(1)$ labels,
so all such ideals together cost $R^{o(1)}$ after normalization.
Apply Hölder, (4) and the harmonic sum bound. For (6) the same
calculation with (5) costs $R^{o(1)} A_J^{k-\kappa}=o(A_J^k)$,
using $A_J\ge R^\beta$. This proves the claims.

For $i\in D$ the projection $j(i)$ fixes $i$. Restricting the
upper norm estimates to $D$ loses only a subpower by its size,
as does the maximum over $a\le\log R$. This proves the upper
bounds in (1).

## Inversion on the records

Suppose $\alpha>0$ and remain on the records above. For a fixed
large integer $A$ and each $a\le A$ truncate (3) at $b\le A/a$.
For the retained terms the
[first mean calculation](torus-hardy-primitive.md#a-compact-shell-observable)
gives
$$
             T_b(x')=Y(x_i/(ab)^d)+O_A(R^{o(1)}),
$$
where the change in center costs a mesh error as before.
Replacing the $k$th powers costs $o_A(A_J^k)$ in $L^{p/k}(I)$
by Hölder. Here $o_A$ tends to zero relative to the indicated
scale for each fixed $A$. Sum over nonzero integral ideals
$\mathfrak a$ of norm $a\le A$ with weights $1/a$. Grouping by
$\mathfrak a\mathfrak b$ cancels every retained term except
the unit. Thus, writing $H_a(i)=H(x_{j(i)[a]})$, we obtain
$$
 \left\|Y_i^k-
       \sum_{N\mathfrak a=a\le A}\frac{H_a(i)}a
      \right\|_{p/k,I}
 \le o_A(A_J^k)
      +C_{p,\beta} A_J^k\sum_{n>A} n^{-1-kd\beta/2+o(1)}.           \tag{7}
$$
The sum of errors from omitted terms uses (5) and the subpower
count of ordered ideal factorizations of norm $n$. We used
(6) only for the finitely many outer terms. Since $kd=4$,
the tail exponent is $-1-2\beta+o(1)$.

Choose $A$ so that the tail costs at most $A_J^k/8$, then take
the blocks sufficiently late. Since $Y_i^k\ge0$, replacing the
sum on the right by its positive part can only improve the
pointwise approximation. Off $j(i)\in B$, we have $Y_i=R^{o(1)}$
in absolute size by the shared-grid variation bound and the
definition of the exceptional set. Consequently,
$$
       \|\mathbf1_{j(i)\in B} Z_{j(i)}\|_{p,I}\gg_{A,k} A_J .
$$
In fact the maximum through $A$ alone suffices. Projection to
$D$ costs multiplicity $R^{o(1)}$, which gives the lower exponent
$\beta$ in (1). Let $\beta\uparrow\alpha$. If $\alpha=0$,
nonnegativity and the upper bounds already suffice.

For $p=\infty$ take the tail and total relative error in (7)
smaller than $2^{-k-2}$ instead. If Hardy fails there are such
record blocks with $\alpha_\infty>0$. At least $R^{\beta-o(1)}$
consecutive sites have $|Y_i|\ge A_J/2$ by the adjacent change
estimate. Each satisfies $Z_{j(i)}\gg_{A,k} A_J$ by (7), with
$j(i)\in B$ and $|Y_{j(i)}|\ge A_J/3$. After removing projection
multiplicity, pigeonhole among the fixed $a\le A$ and pass to a
subsequence. Taking $0<\eta<\beta$ gives the stated many-root
claim and contradicts (2) for $\epsilon=\eta/2$. Conversely Hardy
gives $\alpha_\infty=0$, and the set in (2) is eventually empty.

## The boundary of the method

The Euler inverse is applied to the signed sums **before**
discarding negative terms. The power record makes only the tail
small. This does not force the unit term alone to be large.
In particular no same-site statement with $a=1$ alone follows.
For a fully primitive pair $(k,d)=(2,1)$ the critical weight in
(3) would be $b^{-1/2}$. The analogue of (7) would involve the
majorant $\sum_{n>A} n^{-1/2-\beta+o(1)}$, which cannot be summed
by this argument at the small positive exponents relevant here.
Thus exact squarefreeness for pairs and full primitivity for
quartets are distinguished by the same tensor normalization.

## If the exceptional restriction is released

On all adaptive roots, the undilated reading suffices.
$$
    \alpha_p([H(x_j)]_+^{1/k},D)=\alpha_p(Y,I),\qquad k\le p\le\infty.
$$
The upper bound follows from (1). For the converse use the fixed
$a\le A$ in the norm argument after (7). Each map
$i\mapsto j(i)[a]$ has multiplicity at most $R^{o(1)}$ for fixed
$a$ by the grid spacing and window bounds. Its image lies in
boundedly many comparable dyadic blocks, and the normalized averages
therefore lose at most a subpower. Summing over the fixed $a$
shows that some such block has the required lower exponent.
The same multiplicity bound transfers the many-root conclusion
with $H$ alone if auxiliary roots outside $B$ are allowed.


## Why the input and the positive Euler signal can be disjoint

**PROVED limitation for abstract arithmetic profiles.** In the pure
dilation model underlying (7), let
$$
   (Tf)(n)=\sum_{\mathfrak b}\frac{\mu_G(\mathfrak b)}{N\mathfrak b}
                                     f(n N\mathfrak b).
$$
There is a $\beta>0$ and a profile $0\le f(n)\le n^{-2\beta}$
with $f(1)=1$ such that $Tf$ is strictly negative everywhere
$f$ is positive. In particular positivity of $f$ and polynomial
decay of the normalized records alone do not permit restricting
the positive signed excess to the same exceptional indices.

Let $U$ be cyclic shift on three coordinates, $(Uc)_j=c_{j+1\bmod3}$,
and $c=(1,1,0)$. Choose a finite set of large rational primes
$p\equiv1\pmod4$ and write $v_p=p^{-1-2\beta}$.
For integers supported on those primes put
$f(n)=n^{-2\beta}c_{\Omega(n)\bmod3}$, where $\Omega$ counts prime
factors with multiplicity. Set $f(n)=0$ elsewhere. At supported
integers the three coordinates of $n^{2\beta}(Tf)(n)$ are
$$
                   \prod_p (I-v_p U)^2 c.
$$
Each chosen prime contributes two distinct Gaussian primes of the
same norm, explaining the square.

Put $L=2\pi/\sqrt3$. We can arrange that
$2\sum_p v_p$ is arbitrarily close to $L$ and
$\sum_p v_p^2$ is arbitrarily small. Indeed
$Z(s)=\zeta(s)\sum_{j\ge0}(-1)^j(2j+1)^{-s}$ tends to infinity
as $s\downarrow1$ by the alternating-series bound. In its logarithmic
Euler product only the first powers of split primes can diverge.
The inert primes have norm $p^2$ and the ramified prime gives a
bounded term. Thus the reciprocals of the split primes have
divergent sum. Discard a large initial segment, stop a finite
sum of $2/p$ just above $L$, then take $\beta>0$ sufficiently small.

By the convergent logarithm series for the finite-dimensional
matrices, the product is arbitrarily close to $\exp(-LU)$,
with error in its logarithm bounded by
$|L-2\sum_p v_p|+O(\sum_p v_p^2)$. This exponential acts by
$e^{-L}$ on constants and by $-e^{L/2}$ on the mean-zero plane
since $U$ has the two primitive cubic roots there. Hence at the
two active coordinates its output on $c$ equals
$(2e^{-L}-e^{L/2})/3<0$. The signs persist for sufficiently close
approximation. At the inactive coordinate the output is positive.
The construction is an arithmetic obstruction for the pure Euler
step only. No such profile is asserted for the disk.
