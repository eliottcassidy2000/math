# The different gives a global same-frame height cost

2026-12-12. [Hadamard's integral diagonal seam](https://github.com/eliottcassidy2000/math/commit/8bffa9e6494fc3bde5677c6f46539a92bcdf37f5)
identifies the finite matching ideal. One can also keep the
same marked tensor frame at infinity and optimize the height
of an **actual nonzero integral diagonal lift**. This is an
explicit comparison test for the absolute-shtuka program,
not an effective Roth or Szpiro estimate.

Let \(K\) have degree \(d\), signature \((r_1,r_2)\),
absolute discriminant \(D\), integer ring \(\mathcal O\),
and different \(\mathfrak D\). In \(K\otimes_{\mathbb Q}K\)
mark the diagonal idempotent \(e_\Delta\) whose embedding-pair
coordinates are 1 for equal embeddings and zero otherwise.
Give this full tensor space the maximum absolute value of
its complex embedding-pair coordinates, without changing
the archimedean frame. Then the least height \(H_\Delta\) of
a nonzero element of \(\mathcal O\otimes_{\mathbb Z}\mathcal O\)
supported on the diagonal satisfies
\[
       D^{1/d}\ \le H_\Delta
                \ \le (2/\pi)^{r_2/d}D^{3/(2d)}.
\]
For every quadratic field the exact answer is \(H_\Delta=\sqrt D\).
The minimum height of a rational scalar multiple of the same
idempotent is instead \(D\) for odd fundamental discriminant
and \(D/2\) for even fundamental discriminant.

## 1. From the integral seam to norm and shape

For an integral basis \(\omega_i\) and its trace-dual basis
\(\omega_i^\vee\),
\(e_\Delta=\sum_i\omega_i\otimes\omega_i^\vee\);
the orthogonality of the two embedding matrices shows its
claimed coordinates. An element supported on this factor is
\(e_\Delta(1\otimes a)\) for \(a\in K\). Its integral first
factor coordinates are \(a\omega_i^\vee\), so it is integral
iff \(a\mathfrak D^{-1}\subseteq\mathcal O\), i.e.
\(a\in\mathfrak D\). Its height in the original comparison
frame is exactly \(\max_\sigma|\sigma(a)|\).

For any nonzero such \(a\), set
\(\mathfrak b=(a)\mathfrak D^{-1}\), an integral ideal with
class \([\mathfrak D]^{-1}\). Then
\(|N(a)|=DN(\mathfrak b)\). Thus the lower bound is the
geometric mean of the archimedean coordinates. Equality at
\(D^{1/d}\) holds exactly when \(a\) generates \(\mathfrak D\)
and has all absolute conjugates equal. More precisely for
each eligible \(\mathfrak b\), fix one generator
\(a_{\mathfrak b}\) of \(\mathfrak D\mathfrak b\) and optimize
over its unit translates. The exact height separates as
\[
 \min_{\mathfrak b}
  (DN(\mathfrak b))^{1/d}
  \min_{\epsilon\in\mathcal O^\times}
     \max_\sigma
     \frac{|\sigma(a_{\mathfrak b}\epsilon)|}
          {(DN(\mathfrak b))^{1/d}} .
\]
Here the first term pays the arithmetic ideal class and norm;
the second pays the archimedean imbalance in the *same*
marked frame. The two optimizations need not have a common
winner.

The Minkowski lattice of \(\mathfrak D\) has covolume
\(2^{-r_2}D^{3/2}\). The real intervals and complex disks of
radius \(H\) have volume \(2^{r_1}\pi^{r_2}H^d\).
When this volume exceeds \(2^d\) times the covolume,
two points of the half-body agree modulo the lattice,
and their nonzero difference is a permitted lift.
Taking the limiting threshold proves the upper bound.

## 2. Quadratic equality and the scalar penalty

For fundamental discriminant \(\Delta\) the different is
\(\sqrt\Delta\,\mathcal O\). Its generator \(\sqrt\Delta\)
has all absolute conjugates \(\sqrt{|\Delta|}\), so the
norm bound is attained. For a rational scalar, integrality
means \(a\in\mathfrak D\cap\mathbb Q\). If \(\Delta\) is odd,
write elements in the basis \(1,(1+\sqrt\Delta)/2\).
The square-root part of a rational member of
\(\sqrt\Delta\,\mathcal O\) vanishes only when its rational
value is an integer multiple of \(\Delta\).
For \(\Delta=4d_0\), write the basis as \(1,\sqrt{d_0}\);
the rational members of \(2\sqrt{d_0}\mathcal O\) are the
multiples of \(2d_0\). This proves the two rational thresholds.
For \(K=\mathbb Q(\sqrt2)\), the marked algebraic lift has
height \(\sqrt8\), whereas the least scalar clearing the
seam has height \(4\). The distinction is measurable even
though both lifts use the very same diagonal support.

In particular an integral marked diagonal lift cannot have
bounded height along quadratic fields of growing discriminant.
A definition seeking bounded geometry must explain where this
different cost is carried, rather than normalize it out of
every local chart and assume the global mark stayed cheap.
