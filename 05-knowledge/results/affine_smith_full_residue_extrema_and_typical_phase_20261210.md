# The strongest and weakest full Smith residue fibers

December 10, 2026. The [inhomogeneous full-residue Poisson law](affine_smith_full_residue_inhomogeneous_poisson_20261210.md) removes one coordinate and exposes the rotated output word. Its exact intensity has rigid extrema, and a typical full word still gives the unconditional law. The output phase at a hit has its own exponential mark.

## Exact extremal words

Let \(M=p^t-1\), and for a nonzero **deficiency** residue \(R\bmod M\) put \(\zeta_i=\operatorname{rep}(p^iR)/M\), \(0<\zeta_i<1\). At distance \(s\) below full rank, write \(n=d-1\) and
\[
 \Lambda(R)=\sum_{i=0}^{t-1} V_n(s-1+\zeta_i)
\]
where \(V_n\) is the clipped uniform simplex volume. More generally, for **any** increasing function \(J\) on \((0,1)\), the minimum of \(\sum_i J(\zeta_i)\) occurs at \(R=1\) and the maximum at \(R=M-1\). For strictly increasing \(J\) these are the unique minimizing and maximizing rotation orbits.

Proof: choose a nonzero digit in the base-\(p\) word of \(R\). Follow that same digit through all \(t\) rotations. When it is at position \(j\), the word's value is at least \(p^j\). Thus the rotations of \(R\) dominate those of 1 in a common ordering, with strict inequality somewhere unless the original word consists of one 1 and zeros. Complementing all digits sends \(R\) to \(M-R\) and replaces every phase by \(1-\zeta_i\), giving the other extreme. This extremality also applies to the exact discrete expected count in the canonical model, using the distribution function of the \(n\) free residue coordinates instead of their clipped continuum volume. The proof does not optimize over independent phases; it respects the cyclic word constraint.

## From the weakest fiber to the strongest

Fix \(p\) and suppose \(1\le s=o(d)\) is integral and \(tV_d(s)\to a\in(0,\infty)\). Let \(\lambda\) be the saddle tilt defined by \(\lambda s/d=1-\lambda/(e^\lambda-1)\), so \(\lambda\to\infty\), and put \(L_0=(1-e^{-\lambda})/\lambda\).

The weakest fiber has \(\Lambda(1)\to0\); the strongest has \(\Lambda(M-1)\sim a\lambda\to\infty\). In particular the two conditional no-repair probabilities tend to 1 and 0 respectively, while the typical one tends to \(e^{-a}\). This gives both directions of conditioning bias at the very same threshold, for every endpoint distance \(s=o(d)\), not just fixed \(s\).

For the estimates use the uniform local density bound under the endpoint tilt. At bounded \(v\ge0\),
\[
 \frac{V_n(s-v/\lambda)}{V_d(s)}
       \sim L_0^{-1} e^{-v}.
\]
The ratio is also bounded by \(C L_0^{-1}e^{-v}\) for all \(v\ge0\). Indeed the density of the centered tilted \(n\)-sum in units \(\lambda x\) is \(O(n^{-1/2})\), and for bounded \(v\) its threshold differs from its mean by \(m_\lambda-v=O(1)\). Undo the tilt as in the [endpoint intensity proof](affine_smith_endpoint_simplex_cap_crossover_20261210.md#computing-the-endpoint-intensity-and-the-one-step-collapse). In the minimum orbit, all but \(O(\log d)\) positions have \(\zeta_i\le d^{-2}\). Their total intensity is \(O(tV_d(s)\lambda e^{-\lambda(1-d^{-2})})=o(1)\). The exceptional positions cost \(O(\log d\,V_n(s))=o(1)\), since \(V_n(s)\le s^n/n!\). For the complementary orbit, almost all thresholds are in \([s-d^{-2},s]\). Their volumes are \(V_n(s)(1+o(1))\) by simplex scaling or the tilted density estimate, giving the maximum. Also \(t V_n(s-1)\to0\) by the same tilt; no hit costs more than one unit with high probability, uniformly over all full words at this \(t\).

For completeness, the inhomogeneous blocking argument works throughout \(s=o(d)\) and for the divergent intensity of the maximum. First delete the forced residue coordinate exactly, as in the linked full-residue law. Use \(L=\lceil4\log_p(t+d)\rceil\) free-digit memory. The \(n\)-uniform sum has density bounded by 1, so the total threshold coupling error is \(O(t d p^{-L})=o(1)\), uniformly over the deterministic word. Here \(t\) grows faster than every fixed power of \(d\), but \(\log t=O(d\log d)\): use \(V_d(s)\le s^d/d!\) and \(V_d(s)\ge (s/d)^d\). Each close pair of truncated hits costs at most the earlier hit probability times \(e^{-c_p d}\), because the new column of \(n\) independent digits must sum to \(O(p s)=o(d)\). For bounded intensity use independent blocks of length \(d^2(L+1)\) with \(L\)-site buffers, choosing a phase offset with negligible discarded *mass*. The maximal site probability is superpolynomially small, and the sum of within-block joint probabilities is negligible by the close-pair bound and independence outside distance \(L\). This gives Poisson convergence for bounded limiting intensity measures, including deterministic marks on the sites. For a divergent intensity, the variance is at most \(C(1+L e^{-c_p d})\) times the mean, by the same local bound directly on the circle, giving vanishing no-hit probability. When the intensity vanishes, a union bound suffices.

## Almost every full word and the hit-phase mark

Choose \(R\) uniformly among nonzero residues. With probability tending to one over this choice, the full conditional repair process, retaining digit location \(i/t\) and the deterministic phase mark
\[
 v_i=\lambda(1-\zeta_i),
\]
has the same limit: the Poisson measure of intensity \(a\,dx\, e^{-v}dv\) on the unit circle times \([0,\infty)\). Convergence here means the conditional laws converge in probability over full words. The statement is stronger than averaging desynchronized residues: for a typical single word, its own rotations supply the exponential phase at hits.

Indeed for a continuous bounded test \(g\) on the two coordinates, the expected deterministic intensity is asymptotic to the Riemann sum in location with the one-site integral
\[
 \int_0^1 V_n(s-1+z) g(x,\lambda(1-z))\,dz.
\]
The one-site discrete residue and this integral are interchangeable at total error \(o(1)\) for bounded Lipschitz tests, from the \(1\)-Lipschitz volume and mesh \(1/M\). Setting \(v=\lambda(1-z)\) and using the tilted ratio gives the limit \(a\int dx \int_0^\infty e^{-v}g(x,v)\,dv\), with the exponential bound controlling the infinite tail. For concentration of the deterministic intensity, represent a uniform word by independent raw digits (the forbidden endpoints have probability \(O(p^{-t})\)) and truncate the rotated \(\zeta_i\)'s at \(L\) leading digits. This changes the total Lipschitz reading by \(O_g(t(1+\lambda)p^{-L})=o(1)\). In the truncated sum, terms at circular distance at least \(L\) are independent. Nonnegative terms have sup norm at most \(\|g\|_\infty V_n(s)\), so the variance is \(O_g(L V_n(s))=o(1)\), by bounding each close-pair moment by that sup norm times one expectation. Signed tests follow by splitting into positive and negative parts. Compactly supported tests and the total mass give convergence in probability of the intensity measures. Finally the uniform conditional block proof transfers that convergence to the actual marked repair processes.

Thus a full residue can completely suppress or amplify the repair count, but the exceptional behavior is governed by exact extremal words, not by a failure of Poisson statistics. A typical full word already contains the whole limiting phase distribution.
