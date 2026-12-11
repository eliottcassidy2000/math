# One edited affine digit gives the frontier path spectrum at every odd prime

The exact nonpermutive rates at [five symbols](sharp_nonpermutive_frontier_spectral_radius_p2_p3_p5_20261211.md) and [seven symbols](https://github.com/eliottcassidy2000/math/commit/7a7e494d1a3f95cb16821a08b2594e5abfb9783f) have the same geometric source. For every odd prime \(p\) and radius \(R\) there is a nonpermutive gate with
\[
 \rho=1-\frac{2-2\cos(\pi/p)}{p^R}.
\]
In fact this is the **exact maximum within all gates whose nonpermutive slices are single edits of affine permutations**. The permutive companion slices may be arbitrary permutations. This is a lower bound for the unrestricted maximum at primes above seven, not a claim of sharpness there.

## The finite path

Let \(h=(p-1)/2\) and fold each increment with its negative. Consider the normalized one-defect map \(g(u)=u\) except \(g(0)=1\). For each positive representative \(i=1,\ldots,h\), exactly \(p-2\) source positions give output increment \(i\). The two exceptional positions give \(i-1\) and \(i+1\); at the lower endpoint the first dies, and at the upper endpoint \(h+1\) folds back into \(h\). Thus the unnormalized paired increment matrix is
\[
 A=(p-2)I+\begin{pmatrix}
 0&1&&\\
 1&0&\ddots&\\
 &\ddots&0&1\\
 &&1&1
 \end{pmatrix}.
\]
It is a path with a killed end and a reflected end. For \(h=1\) the extra matrix is simply \((1)\). Its full eigenvalue list is
\[
 p-2+2\cos((2j-1)\pi/p),\qquad 1\le j\le h .
\]
Indeed the sine sequence \(v_i=\sin(i\theta)\) solves the recurrence with \(v_0=0\) and \(v_{h+1}=v_h\) exactly at these angles. The Perron vector for \(\theta=\pi/p\) is strictly increasing in \(i\), and \(\|A\|_2=p-2+2\cos(\pi/p)\) by symmetry and nonnegativity.

An arbitrary single edit of an affine permutation is obtained by translating the input/output, rescaling both by the edit displacement to reduce its normalized displacement to one, and then restoring the original nonzero slope on the output. On paired increments this amounts to simultaneous conjugation by a permutation matrix followed by a column permutation. Therefore **every** such defect matrix has Euclidean operator norm equal to \(\|A\|_2\), whether or not its own Perron eigenvalue reaches it.

## Mixtures and equality

Every permutive slice has all row and column sums \(p\) after folding, because its vertex permutation permutes the unordered edges of the complete graph. Thus its Euclidean norm is \(p\). If \(t\ge1\) slices are single edits and the other slices are permutive, the norm of their sum is at most
\[
 p^R-t(2-2\cos(\pi/p)).
\]
Dividing by \(p^R\) gives the claimed upper bound on the spectral radius in this family. The bound is attained with one normalized edit and identity companions.

For \(p\ge5\) the optimizing gates in this family are exactly the following: one bad slice, of the form \(u\mapsto \pm u+b\) with one value edited arbitrarily to a different symbol, and every other slice an arbitrary dihedral permutation \(u\mapsto\pm u+b\). Indeed in equality the bad matrix must act along its own top singular/Perron direction without changing that direction, and the good matrices must also preserve it. The top right singular vector of a canonical edit followed by a column permutation \(P\) is \(P^\top v\), while its image is a multiple of \(v\). Since the coordinates of \(v\) are all distinct, this forces \(P\) to be the identity, so the actual affine slope is \(\pm1\). Similarly a doubly stochastic matrix fixing a vector with distinct entries must be the identity, by the equality case of averaging the largest coordinate and induction. Preserving the unit-distance cycle is exactly being dihedral.

There are \(2p^2(p-1)\) optimizing bad slices and \(2p\) optimizing good ones. The one-edit description is unique for \(p\ge5\), since two affine maps sharing \(p-2\) or more inputs coincide. With \(M=p^{R-1}\), the resulting count is \(2p^2(p-1)M(2p)^{M-1}\), reproducing the 200 and 588 exceptional slices at five and seven. At \(p=3\) the same rate is \(1-3^{-R}\), but the one-edit descriptors overlap and there are 18 exceptional slices, not 36.

The deficit in this construction is \(\pi^2 p^{-R-2}(1+O(p^{-2}))\). The slowly decaying mode stores a whole distance-to-boundary profile; it is not visible from the one-step survival on the unique killed row alone.
