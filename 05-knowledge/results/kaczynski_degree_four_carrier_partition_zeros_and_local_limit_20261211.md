# Degree-four carrier costs: real zeros in the matching sector, a common local limit beyond it

Use the [ordinary dual component decomposition](hadamard_triangle_carrier_degree4_exact_count_without_heavy_sides_20261211.md)
and Euler's terminal-pocket extension for heavy sides.
Count internal carrier choices by their number of **optional
sides omitted**, after forcing required sides. More generally
one can give each optional omission its own positive activity.

With no heavy side this polynomial is a weighted matching
generating polynomial of the triangle dual (use a private
dummy vertex for a side occurring just once). Thus its zeros
are real and negative by the [Heilmann–Lieb monomer/dimer theorem](https://collaborate.princeton.edu/en/publications/theory-of-monomer-dimer-systems-2/).
In particular the number of omissions at any positive fugacity
is **exactly a sum of independent Bernoulli variables**,
one for each factor \(1+\lambda z\).

The degree-four geometric bound alone does **not** imply
real-rootedness. Take three triangles sharing a side \(uv\),
with outside vertices \(x_1,x_2,x_3\) independent. Force
\(v x_i\) in a lower pair block and leave \(uv\) and all
\(u x_i\) optional. The host has maximum degree four and
the three triangles can use distinct flags. The omission
choices are either a subset of the three \(ux_i\), or the
single shared omission \(uv\). The polynomial is
\[
      (1+z)^3+z=1+4z+3z^2+z^3.
\]
Its derivative has no real zero, so it has a conjugate pair
of nonreal zeros. One bounded pocket already breaks the
Bernoulli-factor description.

Nevertheless for **all** degree-four hosts the full
polynomial is free of zeros in \(|\arg z|<\pi/12\).
Factor it into the ordinary matching sector and bounded
heavy pockets, which are terminal isolated components on
at most six physical vertices. A pocket has at most twelve
physical sides, so degree at most twelve. Every factor has
nonnegative coefficients and nonzero constant term. In
the stated sector all its nonzero terms lie on an open
semicircle after one common rotation and cannot sum to zero.
The matching factors already have negative real roots.
The sector holds for arbitrary positive omission activities,
not just equal ones.

**Local Gaussian law despite the complex pocket roots.**
Use a common fugacity \(z=t\) in a fixed compact subinterval
of \((0,\infty)\), with no further unequal activities. Across
any sequence of such boards for which the variance
\(\sigma^2\) of the omission count tends to infinity, with
mean \(m\), one has
\[
 \sup_{j\in\mathbb Z}
 \left|\sigma\,\Pr(X=j)-
       (2\pi)^{-1/2}\exp(-(j-m)^2/(2\sigma^2))\right|
 \longrightarrow0 .
\]
In fact the factorization gives independent Bernoulli
summands and independent bounded pocket counts. On every
nonconstant pocket, probabilities of omitting zero and one
side are bounded below uniformly: at least one side is
eligible and the number of all subsets is bounded. Its
summand variance is bounded above. Hence the elementary
characteristic-function identity
\[
 |\mathbb E e^{i\theta Y}|^2
 =1-2\sum_{a<b}p_a p_b(1-\cos((a-b)\theta))
\]
bounds its modulus by
\(\exp(-c\operatorname{Var}(Y)\sin^2(\theta/2))\);
for a Bernoulli summand use the exact two-point expression.
Across all factors this bounds the modulus by
\(\exp(-c\sigma^2\sin^2(\theta/2))\).
The total centered third absolute moments are \(O(\sigma^2)\)
by boundedness. At scale \(\theta=u/\sigma\) the centered
characteristic functions therefore tend to \(e^{-u^2/2}\).
Fourier inversion and the global bound give dominated
convergence uniformly in the integer target \(j\).
This is a size law, not a complexity assertion about extracting
an arbitrary binary-weighted cost coefficient.
