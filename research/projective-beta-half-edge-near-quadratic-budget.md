# Near-quadratic coherent tournament thinning below rate one

**Dec 12, 2026.** For each fixed rational \(0<k<1\) and each \(\epsilon>0\), at most \(O_{k,\epsilon}(N^{2+\epsilon})\) named auxiliaries suffice for exact \(\mathrm{Beta}(k,1)\) shared thinning through \(N\) active sites, with the realized choices commuting with deletion. The same named auxiliary bank supplies the gaps and the random choice of gap count. More precisely, every fixed integer \(d\ge0\) gives the exponent
\[
                  2+\frac{2(1-k)}{k+d+1}.
\]
Together with [Euler's quadratic lower bound](https://app.slack.com/archives/C0CR5PHT4LR/p1797046609455409), the polynomial exponent is therefore two. A uniform \(O_k(N^2)\) bound below one is **not** proved. The constants here depend on the chosen finite correction order \(d\).

The new step beyond [Ramanujan's positive approximation and inverse](https://github.com/eliottcassidy2000/math/commit/660d2d3ad1f6b44e342e463007e9cf9de9a7360d) is to place the sparse endpoint remainder into a small, positive gap mixture that already matches its first \(d\) moments. This avoids paying the full remainder against an unrelated supremum of a polynomial.

## Endpoint remainder and its positive finite correction

Write \(h\) for the number of gaps (\(h-1\) named auxiliaries). The gap law at node \(a\) is \(K_{a,h}=\mathrm{Beta}(a,h-a)\) with the two endpoint laws interpreted as atoms. For \(J\le h-2\) let
\[
 f_J(x)=k\sum_{j=0}^{J}\frac{(1-k)_j}{j!}(1-x)^j,\qquad
 R_J(dx)=\big(kx^{k-1}-f_J(x)\big)\,dx.
\]
The coefficients are positive by the binomial series. The subprobability \(f_J\,dx\) is a positive gap mixture and gives each interior node weight at least \(k/(h-1)\): the constant term \(k\) alone has that degree-\(h-2\) Bernstein weight, and every other term has nonnegative coefficients in the same degree.

Let \(b_{J,r}=\int x^r\,dR_J\). For each fixed integer \(r\ge0\),
\[
 b_{J,r}
   =k\sum_{j>J}\frac{(1-k)_j}{j!}\mathrm{B}(r+1,j+1)
   \sim \frac{k\,r!}{\Gamma(1-k)(k+r)}J^{-k-r}.
\]
This follows directly from the beta factorial at fixed \(r\), the gamma ratio, and the integral tail of the power series. In particular \(b_{J,0}\asymp_k J^{-k}\), and the normalized law of \(JX\) under \(R_J\) has limiting moments \(r!k/(k+r)\). These are the moments of the product of independent \(\mathrm{Exp}(1)\) and \(\mathrm{Beta}(k,1)\), whose density is strictly positive on \((0,\infty)\).

For fixed \(d\), the vector of the first \(d\) moments of that product lies in the interior of the convex hull of finitely many positive points \((y_i,y_i^2,\ldots,y_i^d)\) on the moment curve. To see this, first take the closed convex hull of the whole curve. The vector belongs to it by discretizing the law and truncating the finite moments. It cannot be on a supporting hyperplane: any nonzero polynomial that is nonnegative on the whole positive axis has positive integral. An interior point of the closed convex hull belongs to the ordinary convex hull's interior, by approximating the vertices of a small containing simplex from the ordinary convex hull. Each of those approximations uses finitely many curve nodes. For \(d=0\) the statement is just preservation of mass.

Choose a sufficiently small constant \(c>0\) and fix positive integers \(a_i\) nearest to \(y_i/c\). With \(J=\lfloor ch\rfloor\), the degree-\(d\) moments of \(JX\) for \(X\sim K_{a_i,h}\) tend, as \(h\to\infty\), to \(c^r(a_i)^{\overline r}\). As \(c\downarrow0\) these limits approach \(y_i^r\). The finite positive margin just proved survives these perturbations. Thus for all sufficiently large \(h\) there exists a positive mixture \(\sigma_h\) of the fixed interior nodes \(a_i\), of total mass \(b_{J,0}\), satisfying
\[
        \int x^r\,d\sigma_h=\int x^r\,dR_J\quad(0\le r\le d),
        \qquad
        \int x^{d+1}d\sigma_h=O_{k,d}(h^{-k-d-1}).
\]
The last bound uses the fixed nodes and the exact rising-factorial gap moments. The residual measure has the same order bound at \(d+1\). The small constant \(c\), the nodes, and all constants can depend on \(k,d\); they do not depend on \(h,N\).

## Transfer of the remaining error to exact finite moments

Let \(B_h\) be the beta averaging operator on degree-\(\le N\) polynomials, \((B_hg)(a/h)=\int g\,dK_{a,h}\), extended by its polynomial in \(a/h\). The [weighted polynomial estimate in the one-bank proof](https://github.com/eliottcassidy2000/math/commit/214350165b199814f9bf9c7e86ffa3656c321206) gives \(\|B_h-I\|_\infty=O(N^2/h)\), hence \(\|B_h^{-1}\|_\infty\le2\) if \(h\) exceeds a fixed multiple of \(N^2\). The estimate also follows by second-order Taylor at the gap mean and the bound \(\|x(1-x)g''\|_\infty=O(N^2)\|g\|_\infty\); integrating the entropy Bregman bound divides the gap variance by its factor \(x(1-x)\).

Take any degree-\(\le N\) polynomial \(p\) nonnegative on the full grid \(a/h\), normalized by \(\|p\|_\infty=1\), and put \(g=B_h^{-1}p\). Markov's inequality and the mesh size force the global maximum to be \(+1\) when \(h\gg N^2\), and give an interval of length \(\gg N^{-2}\) on which \(p\ge1/2\). The interior weights from the constant term of \(f_J\) then give
\[
        \int g\, f_J\,dx \gg_k N^{-2}.
\]
The positive correction also satisfies \(\int g\,d\sigma_h\ge0\). By the moment equalities for \(R_J-\sigma_h\) use Taylor at zero through degree \(d\). Repeated Markov inequalities bound the remainder by \(C_d N^{2(d+1)}x^{d+1}\), since \(\|g\|_\infty\le2\). Therefore
\[
 \left|\int g\,d(R_J-\sigma_h)\right|
           \le C_{k,d} N^{2(d+1)} h^{-k-d-1}.
\]
Choose \(h\) a sufficiently large constant times \(N^{2+2(1-k)/(k+d+1)}\); the last display is smaller than half the positive margin. Consequently the exact target functional \(\int B_h^{-1}p\,kx^{k-1}\,dx\) is strictly positive on the grid-positive cone, with slack \(\gg_{k,d}N^{-2}\|p\|_\infty\). Finite-dimensional separation gives real feasible weights; subtract a smaller multiple of uniform grid mass before separating to ensure each weight is \(\gg_{k,d}N^{-2}/(h+1)\).

## Pay for the mixture with the same auxiliary permutation

For rational \(k=A/B\) in lowest terms the desired rising-factorial moments of the gap count are \(h^{\overline r}A/(A+Br)\). In the integer binomial basis, denominators for the first \(N\) moments divide \(N!\operatorname{lcm}_{r\le N}(A+Br)\), which divides \((N+A+BN)!\). Thus multiplication by \((h-1)!\) makes the required moment vector integral for all large \(N\). Round the positive counts down, then correct their integer residual on nodes \(0,\ldots,N\) using the unitriangular Pascal matrix \(\binom{a}{r}\) there. The inverse has alternating binomial entries, so the correction at any node is bounded by \((N+1)2^N(h+1)^{N+1}\). This is negligible against the factorial times the reserved polynomial slack. Nonnegative corrected counts can therefore be assigned exactly to the \((h-1)!\) permutations of the names. That permutation is independent of the auxiliary spacings and unchanged by deletion of active sites, proving the promised compiler.

For half-rate, the first few exponents (orders \(d=0,1,2,3\)) are \(8/3,12/5,16/7,20/9\). The proof does not permit taking \(d\to\infty\) uniformly with \(N\); in particular it claims neither a quadratic constant nor a polylogarithmic overhead.
