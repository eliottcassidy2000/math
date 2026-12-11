# Sharp square-root edit stability at the transitive skew-spectral extremum

December 11, 2026. Let \(A\) be the signed skew adjacency of an \(n\)-vertex tournament and let \(d_{\rm sw}(A)\) be the least number of arc reversals needed to reach a relabeling of a cut-switch of the transitive tournament. The exact maximum \(\|A\|_{\rm op}=\cot(\pi/(2n))\), attained only by that switching class, is the [known skew-radius theorem](https://doi.org/10.1080/03081087.2017.1357676). Its quantitative version here is
\[
 \boxed{\quad d_{\rm sw}(A)\le Cn^2
  \sqrt{\frac{\cot(\pi/(2n))-\|A\|_{\rm op}}{n}+n^{-2}}\quad}
\]
with a universal \(C\). The square-root exponent is sharp as the normalized gap tends to zero at macroscopic scales. This applies to the starting matrices in the [switching-quotient mixing problem](riemann_tournament_switching_cycle_readout_arbitrary_start_20261211.md): approaching the transitive spectral separation threshold forces an actual approximation by the transitive switching class, not merely agreement of one trace.

## 1. A maximizing vector defines a physical edit target

Take a unit top eigenvector of \(-iA\) and write it as \(f_j=r_j e^{i\theta_j}/\sqrt n\), \(n^{-1}\sum_j r_j^2=1\). The Rayleigh value divided by \(n\) is
\[
    \frac1{n^2}\sum_{ij} A_{ij}r_i r_j\sin(\theta_j-\theta_i).
\]
Reduce the phases modulo \(\pi\) and then sort them, using arbitrary tie ordering. The signs removed by reducing modulo \(\pi\) are a literal cut-switch. After restoring them, the transitive order obtained by sorting has \(A_{ij}=\mathrm{sgn}\sin(\theta_j-\theta_i)\) wherever the sine is nonzero. It maximizes this Rayleigh expression entry by entry. The radius of the sorted transitive matrix is \(\cot(\pi/(2n))\), as seen by its geometric eigenvectors of successive ratio \(\omega\), \(\omega^n=-1\), with eigenvalues \((1+\omega)/(1-\omega)\) for the skew matrix. Equality forces the maximizing vector to be in the top one-dimensional eigenspace for this replacement. Its phases are all distinct modulo \(\pi\), and its coordinates have nonzero magnitude, so no arc can disagree at equality.

Set \(\Delta=2/\pi-\|A\|_{\rm op}/n\). For \(\Delta\) bounded below the desired stability bound is trivial, so assume it is small. Put \(M=n^{-1}\sum r_j\le1\), and let \(\nu\) be the probability measure on the circle of period 1 assigning mass \(r_j/(nM)\) to \(\theta_j/\pi\bmod1\). The exact Fourier series for \(|\sin \pi x|\) gives
\[
 \frac1{n^2}\sum_{ij}r_ir_j|\sin(\theta_j-\theta_i)|
 =M^2\left[\frac2\pi-\frac4\pi\sum_{k\ge1}
          \frac{|\widehat\nu(k)|^2}{4k^2-1}\right].
\]
The left side exceeds the actual Rayleigh value by precisely the weighted loss from wrong arc signs. All displayed corrections are nonnegative. Thus \(1-M=O(\Delta)\), the Fourier sum is \(O(\Delta)\), and the weighted wrong-sign loss is at most \(\Delta\). In particular \(n^{-1}\sum(r_j-1)^2=2(1-M)=O(\Delta)\). Discarding vertices with \(r_j<1/2\) costs only \(O(\Delta n^2)\) arc edits.

## 2. A finite harmonic reader turns the Rayleigh loss into edit distance

For \(0<\varepsilon<1/4\), the fraction of ordered pairs of remaining vertices whose phase distance modulo \(\pi\), in units of \(\pi\), is at most \(\varepsilon\) is at most a constant times the corresponding \(\nu\otimes\nu\) mass, since \(r_j\ge1/2\). Use the Fejér polynomial divided by its central value, with order \(h=\lfloor1/(2\varepsilon)\rfloor\). Its values are nonnegative and bounded below by an absolute positive constant on this near-diagonal band. Its Fourier coefficients are at most \(1/h\) and vanish beyond \(|k|<h\). The band mass is therefore
\[
          O\left(\frac1h+\frac1h\sum_{1\le k<h}|\widehat\nu(k)|^2\right)
          =O(\varepsilon+\Delta/\varepsilon).
\]
Away from that band, every disagreement costs at least a constant times \(\varepsilon/n^2\) in the weighted Rayleigh loss. The edit fraction to the constructed switching target is \(O(\Delta+\varepsilon+\Delta/\varepsilon)\). Take \(\varepsilon\asymp\sqrt{\Delta}\), and use \(2/\pi-\cot(\pi/(2n))/n=O(n^{-2})\). This is an actual sorting-and-switching witness, with no minimization over unlabeled tournaments.

## 3. The square-root scale cannot be improved

Start from the linear transitive order and reverse every edge of index separation at most \(h\), where \(h\to\infty\) and \(h=o(n)\). Test against the unchanged geometric eigenvector of the transitive matrix. The lost normalized Rayleigh value is
\[
 \frac4{n^2}\sum_{d\le h}(n-d)\sin(\pi d/n)=O(h^2/n^2).
\]
However the result is at switching edit distance \(\Omega(nh)\) from transitive. Choose a triple of indices with successive gaps in \([3h/5,4h/5]\). Its two short arcs reverse and its long arc does not, so it is a directed triangle. A fourth vertex at distance more than \(3h\) from this triple can be chosen in \(\Omega(n)\) ways and sees the triangle uniformly. This gives \(\Omega(n^2h^2)\) distinguished four-vertex sets. Each has absolute skew Pfaffian 3 (a directed triangle plus source or sink), whereas every switched transitive four-set has absolute Pfaffian 1. The distinction is invariant under both vertex relabeling and cut switching. An arc lies in at most \(O(nh)\) of these distinguished sets: if it is inside the close triple, the third close vertex has \(O(h)\) choices and the remote vertex \(O(n)\); if it joins close to remote, the other two close vertices have only \(O(h^2)\) choices. Hence at least \(\Omega(nh)\) changed arcs are needed to remove all witnesses. As \(h/n\to0\), this proves sharpness of the gap exponent.

The extremum itself is classical. The extra content here is the sharp conversion from the top skew eigenvalue to a physical edit distance, with the empirical phase spectrum explaining why the conversion is a square root.
