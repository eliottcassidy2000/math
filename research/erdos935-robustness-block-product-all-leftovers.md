# Block-product law for robustness of all optimal cut banks

The [near-optimal volume](https://github.com/eliottcassidy2000/math/commit/fa988ce87c1b999c0ad6cae697cd336c03c0a531) and [Euler's two-hit, one-extra law](https://github.com/eliottcassidy2000/math/commit/d8f25b95d70f334afa5ac7e6d6f9aae15110754d) extend to a product distribution for arbitrary required hits and leftovers. The weights can still be nonuniform at infinite surplus, unlike the one-extra case.

Write \(k=(m+1)r+t\), \(0\le t<r\), \(m\ge1\), in the strict split regime. Each optimum consists of \(m+1\) ordered blocks with lengths \(r+t_i\), \(\sum_{i=0}^{m}t_i=t\). Use the volume theorem's \(G,B,\rho,\lambda\), and put \(A=G+rB=s^{r-1}\). The limiting weight of an optimal bank under uniform surplus-gap measure conditioned on being \(\varepsilon\)-optimal, as \(\varepsilon\downarrow0\), is proportional to
\[
 (O_{t_0}O_{t_m}\prod_{i=1}^{m-1}I_{t_i})^{-1},
\]
where empty products are one and
\[
\begin{split}
 I_u&=(1-\rho)^{r+u-1} B^{2u}(u!)^2(A+Bu)^{r-u-1},\\
 O_u&=((1-\rho)B)^u u!
 \prod_{i=1}^u(\lambda+Bi)
 \prod_{i=u+1}^{r-1}\bigl[G+B((1-\rho)(r+u)+\rho i)\bigr].
\end{split}
\]
The exact normalizer is \([z^t](\sum_{u=0}^{t}z^u/O_u)^2(\sum_{u=0}^{t}z^u/I_u)^{m-1}\). Thus the cut partition needs only a one-variable coefficient read, not a sum over every configuration.

## Match the margins by block type

In an internal block of length \(r+u\), index unchecked gaps by distance \(d\) from the left selected cut. The leftmost \(u\) and rightmost \(u\) are within \(r-1\) of one cut only; the factors are \((1-\rho)B\) times the distances \(1,\ldots,u\) on each side. At each of the remaining \(r-1-u\) gaps both cuts are seen, with distance sum \(r+u\); its margin is \((1-\rho)(G+B(r+u))\). This gives \(I_u\).

In a left outer block count unchecked gaps \(i=1,\ldots,r+u-1\) from the boundary. For \(i\le u\) the only contribution is the boundary and horizon read \(\lambda+Bi\). For \(u<i<r\) a selected cut at \(r+u\) lies within \(r-1\), and the boundary formula becomes \(G+B((1-\rho)(r+u)+\rho i)\). For \(i\ge r\) only the adjacent interior cut matters, giving the factors \((1-\rho)B\) times \(u,u-1,\ldots,1\). The right outer block is its reflection. The shared Gaussian and horizon factors in the near-optimal volume are independent of the block assignment, so the products above give exactly the relative weights.

## Internal balance and an outer penalty

The sequence \(I_u\) is strictly log-convex on \(0,\ldots,r-1\) whenever there is an interior index to test. To see this, discard linear terms in \(\log I_u\) and write the remainder as \(2\log(u!)+f(u)\), \(f(x)=(r-1-x)\log(A/B+x)\). Here \(A/B=1/(1-s)>r\). For \(1\le u\le r-2\), on \(x\in[u-1,u+1]\),
\[
 -f''(x)\le (3r+x-1)/(r+x)^2
 \le 4(u+1)/(2u+1)^2 < 2/(u+1).
\]
The middle bound follows by decreasing \(x\) to \(u-1\) and \(r\) to \(u+2\). The second difference of a twice differentiable function is the integral of its second derivative against the unit tent, and \(2\log((u+1)/u)>2/(u+1)\) is the factorial second difference. This proves strictness. Thus at fixed total over internal blocks, spreading leftovers as evenly as possible gives the largest weight.

For \(\rho>0\), \(O_u/I_u\) strictly increases in \(u\):
\[
 \frac{O_u}{I_u}
 =(1-\rho)^{-(r-1)}
 \prod_{i=1}^u\left(1+\frac{\lambda}{Bi}\right)
 \prod_{d=u+1}^{r-1}\left(1-\frac{\rho Bd}{A+Bu}\right).
\]
Incrementing \(u\) adds a factor greater than 1 in the first product, deletes one factor below 1 in the second, and increases the remaining factors there. Consequently, if one outer block carries more leftovers than some internal block, swapping their allocations strictly improves the weight. This is an exact ordering rule, not a claim that all leftovers always go inside at finite surplus.

For fixed \(\varepsilon\downarrow0\) law followed by the large-surplus limit \(\rho\to0\), outer and inner factors coincide, but \(I_u\) is still strictly log-convex: split assignments retain an advantage. Example: \(r=3,k=11,s=3/4\). There are three clustered allocations of two leftovers and three split allocations. At \(\rho=0\) each split allocation has weight \(I_0 I_2/I_1^2=64/25\) times each clustered one. The split event has probability **64/89**, hence the long-surplus distribution is not uniform. Conversely if there is at least one internal block, as \(\rho\to1\) the conditional weight concentrates on assignments with no outer leftovers: every outer leftover removes one power of \(1-\rho\) from the denominator of the weight.

The leftovers themselves are a Ferrers-style box of nonnegative allocations, while [open-leg transport](https://github.com/eliottcassidy2000/math/commit/b018c57fe9d14b2ee18018de404ca1b42c4ee8d7) suggests keeping separate internal and exterior factors before the coefficient read. The [cyclic carry transfer](https://github.com/eliottcassidy2000/math/commit/6449c028342225c330dddd890c5aad4833f87034) likewise suggests marking the actual boundary in a product rather than normalizing it away. These weights describe the fully spaced pulse model, not pointwise Erdős #935.
