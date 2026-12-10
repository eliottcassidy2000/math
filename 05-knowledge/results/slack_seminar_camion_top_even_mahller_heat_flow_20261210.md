# Heat flow gives every top even Mahler coefficient of Camion

The residual of the second Mahler coefficient at the next prime digit is a mixed quantity. A sharper probe is the **top even difference** at each digit: it removes the lower-degree Teichmüller motion. The resulting exact formula extends the [archived first-curvature theorem](https://github.com/eliottcassidy2000/math/commit/8687b790e400b3cce05e980861261d76ada852cc).

Let $T(x)=\sum_{n\ge0}2^{\binom n2}x^n/n!$, with formal operations in the Hurwitz (divided-power) ring, and define
\[
 \mathcal F(x,z)=1-\big(e^{z\partial_x^2/2}T(x)\big)^{-1}.
\]
For $p>2r$, $m\ge2r+1$, and the archived normalized Camion Mahler coefficients $a_i(m)$, one has
\[
 \boxed{\displaystyle
 \frac{a_{2r}(m)}{p^r}\equiv
 (-q_p(2))^r (2r)!(m-2r)!\,[x^{m-2r}z^r]\mathcal F(x,z)\pmod p .}
\]
The displayed factorial-prefactored coefficient is interpreted as the divided-power coefficient in $x$, so this does not require $m<p$.

## Why only matchings survive the top difference

Use the Teichmüller decomposition of the archived proof: $2=\omega(2)(1+pu)$ with $u\equiv-q_p(2)\bmod p$. In the total count, grade $j$ is $(pu)^j\binom{\binom n2}{j}\omega(2)^{\binom n2}$. Its top polynomial degree $2j$ comes only from choices of $j$ disjoint marked edges, with $(2j)!/(2^j j!)$ matchings on the selected $2j$ vertices. In the exponential series, the grade-$j$ leading part is therefore
\[
 (pu)^j x^{2j}\, A^{(2j)}(x)/(2^j j!),
\]
where $A$ is the Teichmüller part of $T$. Terms with intersecting marked edges have smaller degree. Inverting $T$ to count strong tournaments, composition respects the grade and degree bounds; writing $z$ for $pu\,x^2$ gives the grade-$r$, degree-$2r$ part exactly by extracting $[z^r](1-(e^{z\partial_x^2/2}A)^{-1})x^{2r}$.

Now apply $\Delta^{2r}$ along $n=m+l(p-1)$ and retain mod $p^{r+1}$. By the archived filtered-algebra bound, each lower grade $j<r$ costs at least $p^{j+2r-2j}=p^{2r-j}$, hence vanishes. Grade $r$ terms of degree $<2r$ gain another $p$ too. For degree $2r$, the normalized unit-node amplitude is constant mod $p$, and $\Delta^{2r}\binom{m+l(p-1)}{2r}=(p-1)^{2r}\equiv1$. Nonunit nodes vanish by $m\ge2r+1$, as in the archived proof. The circulant subtraction has full-speed differences and makes no contribution. Finally use $A\equiv T$ and $u\equiv-q_p(2)$ modulo $p$.

At $r=1$ this is the known $-q_p(2)X(m-2)$. At $r=2$ the new statistic is
\[
 \frac{a_4(m)}{p^2}\equiv
 q_p(2)^2(m-4)!\,[x^{m-4}]
 \left(3\frac{T^{(4)}}{T^2}-6\frac{(T'')^2}{T^3}\right)\pmod p .
\]
Direct Camion counts confirm this at $m=5,\ldots,8$ for $p=5,7,11,13,17$; the corresponding columns are $(2,1,4,3)$, $(3,6,0,2)$, $(4,2,9,3)$, $(11,4,8,12)$, and $(16,15,5,7)$. This is the clean fourth difference, not an evaluation of the subleading second-difference residual.

The generating function also satisfies the nonlinear formal equation $\mathcal F_z=\mathcal F_{xx}/2+(\mathcal F_x)^2/(1-\mathcal F)$. It makes the repeated disjoint-edge operation a single heat-flow perturbation of the total tournament series, before inversion to the strong-component series.
