# The square-root gap for a single growing transitive block is sharp

**PROVED**, using the classical lower bound for nonzero linear forms in logarithms. Given a fixed exterior budget $C\ge2$, let $\mathcal H_C$ comprise the ordinary tournament Hamilton counts attainable with a nonempty transitive homogeneous block and at most $C$ exterior vertices. The width may depend arbitrarily on the target. Write $E_p=2^{p-1}(2^p-1)$ for every integer $p\ge2$. There is an explicitly enumerable integer $b_C$ such that for all sufficiently large $p$ the **closest attainable height** is exactly
\[
                     2^{2p-1}+b_C=E_p+2^{p-1}+b_C .
\]
In particular the minimum absolute error is asymptotic to $\sqrt{E_p/2}$. Every fixed exterior budget hits at most finitely many of either neighbor, even if growers choose different templates and widths at every exponent. The proof applies to all formal exponents; no assumption about the infinitude of Mersenne primes is needed.

This strengthens the [earlier bounded-panel finiteness result](../chanpak_tiling_viewpoint_20261123/TARGET.md). Here some dominant bases are themselves powers of two, so multiplicative independence alone would leave precisely the dangerous case. The factorial symmetry of return paths removes it.

## Which heights survive at the square-root scale?

Fix the exterior orientation and the cut. Write its positive-width height as $H(w)=\sum_{j=1}^r a_jj^w$ with $a_r>0$. The [return-path formula](../chanpak_square25_dilation_20261123/EXTENSIONS.md) gives $(r-1)!\mid a_r$. In particular if $r\ge4$ the leading coefficient is divisible by 3. For any fixed $D>0$, suppose $|H(w)-E_p|\le D2^p$ with large $p$. A constant profile has no such hits. For $r\ge2$, comparison of leading terms gives $w\asymp p$ and $a_r r^w\asymp 4^p$. Consequently, with $X=2^{2p-1}$,
\[
 \left|\frac{a_r r^w}{X}-1\right|
 \ll 2^{-p}+\left(1-\frac1r\right)^w.
\]
The right side decreases exponentially in $p$. If the left side is nonzero, the linear form $\log(2a_r)+w\log r-2p\log2$ has a lower bound polynomial in $1/p$, with constants depending only on the template. This is the positive-rational case of Matveev's theorem. Equivalently, factor the bases into rational primes and apply the linear-form bound to the independent prime logarithms. The exponential and polynomial bounds are incompatible for large $p$. [Matveev, *An explicit lower bound for a homogeneous rational linear form in the logarithms of algebraic numbers II*](https://www.mathnet.ru/eng/im314)

Thus $2a_r r^w=4^p$ exactly. Both $r$ and $a_r$ are powers of two. Since $3\mid a_r$ when $r\ge4$, the only surviving profiles have $r=2$, $a_2=2^h$, and $w=2p-1-h$. They give $H(w)=X+a_1$. Conversely every such profile gives that height at every sufficiently large exponent. There are only finitely many orientations and cuts on at most $C$ vertices. Define $b_C$ as the minimum $a_1$ among their binary profiles with $a_2$ a power of two. This set is nonempty: blowing up one vertex of a directed triangle gives $2^w+1$. This supplies a candidate within $2^p$ of the target, so the closest height must be one of the finitely many $X+a_1$. All are above $E_p$ eventually. Taking the smallest proves the claim.

The same argument describes any fixed multiple of the square-root window. Every hit for large $p$ lies on one of those explicitly enumerable translates of $X$, subject to lying in the chosen window. It also explains why passing from a single large block to independent growing blocks changes the question: two binary factors can supply a leading base four without four visits to either block.

## A quantitative necessary exterior size

There exist absolute, effectively computable constants $c>0,p_0$ such that any tournament with
\[
                 |H-E_p|\le 2^{p-2},\qquad p\ge p_0 ,
\]
has at least $c\sqrt p/(\log(2p))^2$ vertices outside **each** transitive homogeneous block. This asymptotic statement does not provide the numerical threshold used at 61. [The finite bound there](BOX.md) comes from integer arithmetic instead.

Let the exterior size be $m\ge2$ and take $m\le p$ since larger exteriors already satisfy the result. For each exterior ordering the inclusion–exclusion over obligatory gaps has absolute coefficient sum at most $2^{m+1}$. Thus $\sum |a_j|\le M=m!2^{m+1}$ and $r\le m+1$. Write $L_m=\log(2m)$, so $\log(2M)\ll mL_m$. It suffices to consider $m\le c_0\sqrt p/\log^2(2p)$ with fixed $c_0\le1$. Then $M=\exp(o(p))$, uniformly. A constant height is too small. For a growing profile, the upper bound $H\le Mr^w$ gives $w\gg p/L_m$. Conversely pick a feasible exterior order with at least two gaps. If $w\ge m+1$, place one vertex in each required gap and freely assign all remaining vertices to two allowed gaps. This gives $H\ge2^{w-m-1}$. Hence $w=O(p)$ also when $w<m+1$.

Now $H/(a_rr^w)=1+O(M e^{-w/r})$. Under the assumed bound on $m$, $w/r\gg p/(mL_m)$ dominates $\log M$ for all sufficiently large $p$. Comparing to $X$ yields
\[
 \left|2a_r r^w2^{-2p}-1\right|
 \le \exp\!\left(-c_1\frac{p}{m L_m}\right)
\]
for an absolute $c_1>0$. In the nonzero case Matveev's bound for at most **three** positive rational logarithms gives a lower bound $\exp[-c_2\log(2a_r)\log(2r)\log(2p)]$ for the same quantity. Trivial log factors may be omitted in this standard multiplicative formulation. Its logarithmic cost is $O(mL_m^2\log(2p))$. Together these imply $p\ll m^2 L_m^3\log(2p)$, which yields the stated lower bound. In the equality case the preceding factorial argument gives $H=X+a_1$ with $|a_1|\le M<2^{p-2}$ for large $p$. This violates the required distance. Exterior orders zero and one give transitive tournaments. All constants can be taken from the explicit rational bound and elementary estimates.

## Finite offsets

For the following budgets the exact offset $b_C$ is

| Exterior budget $C$ | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
|---|---:|---:|---:|---:|---:|---:|---:|
| $b_C$ | 1 | 1 | 1 | 1 | −37 | −159 | −739 |
| An attaining slope $a_2$ | 1 | 1 | 1 | 1 | 64 | 256 | 1024 |

[NEAREST.cpp](NEAREST.cpp) enumerates marked quotients, selects exactly the marks with return matching number one, and computes $a_2=(H(2)-H(1))/2$ and $a_1=H(1)-2a_2$. A bipartite graph has matching number one exactly when it has a nonempty edge set with a common endpoint. A transitive source can pad a smaller exterior without changing the profile, so the census at exactly $C$ includes every attainable intercept from smaller budgets. The finite offsets are checks on the extremal profiles; the eventual nearest-height proof also controls every other growth base.

To reproduce the offset table, use the following commands in this directory. The budget is one less than the quotient order.

~~~sh
c++ -O3 -std=c++17 NEAREST.cpp -o /tmp/chanpak-nearest-offset
for n in 3 4 5 6 7 8 9; do
    gentourng -q "$n" | /tmp/chanpak-nearest-offset "$n"
done
~~~
