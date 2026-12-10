# Exact mixed-budget distinguishability for one Collatz lift swap

December 10, 2026. [Hadamard's two-letter commutator](https://github.com/eliottcassidy2000/math/commit/53593372fcedc30006760ce070d6af63479a7917) proves all color splits of the budget retain the starting trits; [Euler's coefficient generating function](https://app.slack.com/archives/C0CR5PHT4LR/p1796884740879289) records the signed-word norm. Simplifying the coefficient counts gives explicit polynomials in the split, identifies the **strongest split**, and gives the exact joint distance if a random split is observed rather than prescribed.

Use the same swap of the colors at positions \(1,L+1\), \(L=2\cdot3^{a-1}\), and fix total odd budget \(b<a\), \(b\ge2\). If the red count is \(r\), two distinct surviving start classes have total-variation distance
\[
 \mathrm{TV}_{b,r}=\frac{N_b(r)}{\binom Lr\binom L{b-r}}.
\]
For \(b\ge5\) the numerator is the following integer:

| red count \(r\) | \(N_b(r)\) |
|---|---:|
| \(0\) | \(2b-2\) |
| \(1\) | \(8b-16\) |
| \(2\) | \(18b-52\) |
| \(3\le r\le b-3\) | \(16(r-1)(b-r)-8r\) |
| \(b-2\) | \(24b-80\) |
| \(b-1\) | \(12b-30\) |
| \(b\) | \(4b-8\) |

The short rows at \(b=2,3,4\) are respectively \((2,4,2)\), \((4,8,8,4)\), and \((6,16,20,18,8)\). At every \(b\ge4\) the unique strongest split is **all red**, despite the larger numerators of many mixed splits: conditioning on the pure split shrinks its denominator more. At budgets 2 and 3 the two pure splits tie and all mixed splits are weaker.

## Count the three classes of words

With \(z,w\) the two weights, write \(\Delta=w-z\), \(X=1+zA\), \(Y=1+wA\), and let \(B_z=\sum_{i\ge1}(-z)^{i-1}B^i\) (similarly \(B_w\)); put \(A_z=\sum_{i\ge1}(-z)^{i-1}A^i\). The two-letter product from the swap gives its difference from identity as
\[
 X\,[\Delta^2(B_z A_z-A_z B_w)-\Delta^3 B_z A_z B_w]\,Y^{-1}.
\]
This follows by writing its middle factors as \(R S R^{-1}\), \(R=1+\Delta B_z\), \(R^{-1}=1-\Delta B_w\), \(S=1+\Delta A_z\), and subtracting \(S\), since \(XS=Y\). We organize the coefficients into disjoint word classes before taking absolute values.

* **One \(B\)-run, starting with \(B\).** The words are \(B^i A^k\), \(i,k\ge1\). Their coefficient, up to sign, is \(z^{i-1}\Delta(w^k-z^k)\). Its four unsigned contributions have \(z\)-exponents \(i-1,i,b-1,b\). The only coincident exponents within a word have the same sign, so the total at \(r\) is
\[
 1_{0\le r\le b-2}+1_{1\le r\le b-1}
   +(b-1)(1_{r=b-1}+1_{r=b}).
\]
* **One \(B\)-run, starting with \(A\).** The words are \(AB^j A^k\), \(j\ge1,k\ge0\). Their combined coefficient up to sign is
\[
 \Delta\,[z^j(w^k-z^k)+\Delta w^{j+k-1}].
\]
Crucially the two terms are combined before taking absolute values. For \(j=b-1\) the first term vanishes. Otherwise it contributes at exponents \(j,j+1,b-1,b\) with signs \(+,-,-,+\); the second term contributes \(+1,-2,+1\) at exponents \(0,1,2\). Counting the cancellations gives contributions \(b-1,\,2b-3,\,b-1\) at \(r=0,1,2\); \(2\) for \(3\le r\le b-2\); \(b-1\) at \(r=b-1\ge3\); and \(b-2\) at \(r=b\), for \(b\ge3\), with the already stated short rows at the bottom.
* **Two \(B\)-runs.** Words are \(A^\epsilon B^i A^\ell B^j A^k\) with \(i,\ell,j\ge1,\ k\ge0,\ \epsilon\in\{0,1\}\). Each is unique. Set \(t=\epsilon+i+\ell-2\), so the coefficient has absolute polynomial \((z+w)^3 z^t w^{b-t-3}\). For given \(t\), there are \(2t+1\) first-run choices and \(b-t-2\) choices of \(j,k\). Thus this class contributes
\[
 \sum_{t=\max(0,r-3)}^{\min(b-3,r)}
       (2t+1)(b-t-2)\binom3{r-t}.
\]
Adding gives the table. In the interior, the last sum is the quadratic average over a three-bit binomial and simplifies to \(16(r-1)(b-r)-8r-4\); the other two classes each add 2.

The normalization is exact because the two shifted signed defects have disjoint supports: reduction modulo \(3^b\) identifies each chronological two-letter word, and its shift from a different surviving start is a nonzero multiple of \(3^b\). Thus the absolute word-coefficient count is the TV numerator, not merely an upper bound.

## Strongest split and the value of revealing a random split

For mixed splits the denominator satisfies
\[
 \binom Lr\binom L{b-r}\ \ge\ \binom Lb\binom br,
\]
because the left side selects two subsets independently and the right restricts them to disjoint subsets of one \(L\)-set. The inequality is strict for positive mixed counts. From the table \(N_b(r)\le(4b-8)\binom br\) for all mixed splits at \(b\ge3\): for \(r=1,b-1\) use the boundary rows, and for the interior use \(N_b(r)\le4b^2\), dominated by \((4b-8)\binom b2\) once \(b\ge5\). The short rows check the remaining cases. Comparison with the pure-blue numerator gives the stated maximizers.

Alternatively, choose a uniform set of \(b\) odd positions among all \(2L\), then **reveal** the number in each color alongside the endpoint. The split law is independent of the start. Averaging conditional TV cancels the split denominators exactly, giving the joint distance
\[
 \boxed{\displaystyle
 \frac{\tfrac43(b-2)(2b-3)(b-1)+12b-20}{\binom{2L}{b}}\qquad(b\ge3).}
\]
For \(b=2\) its numerator is 8. The formula follows by summing the three word classes: \(4(b-1)\), \(8b-16\), and \(8\sum_{t=0}^{b-3}(2t+1)(b-t-2)\), respectively. If the split is **not** revealed, the endpoint distances vanish, because the full uncolored time window is two complete clocks. This comparison isolates an exact amount of information carried by revealing the register, still in the symbolic residue chain rather than a deterministic Collatz itinerary.
