# Multiple cube punctures are controlled by dual-code coset weights

The [one-point halved-cube puncture](slack_seminar_edge_ladder_punctured_halved_hypercube_20261210.md) gives both edge rails. Puncturing a whole binary **linear code** gives a separate rank-one seam for every character of the code. Its input is an exact familiar coding invariant: the weight enumerator of one coset of the dual code. This separates the information recorded by each perspective.

Let \(E=\{x\in\mathbb F_2^m:\sum x_i=0\}\), let \(W\le E\), and let \(L=mI+2B_m\) on \(\ell^2(E)\), where \(B_m\) joins vertices at distance two. Puncture all sites \(W\), equivalently compress \(L\) to functions vanishing there. Translation by \(W\) preserves both \(L\) and the punctures. In the sector of a character \(\chi:W\to\{\pm1\}\), the functions supported on \(W\) form a single line, spanned by the normalized vector \(w_\chi=|W|^{-1/2}\sum_{x\in W}\chi(x)\delta_x\). Thus each sector is punctured once.

The Walsh frequencies in the sector are the labels \(a\in a_\chi+W^\perp\), quotient by the all-ones vector, where \((-1)^{a_\chi\cdot x}=\chi(x)\) on \(W\); here \(\perp\) is taken in the full binary space. Each of these labels sees eigenvalue \(d=(m-2|a|)^2\) and the same mass \(|W|/|E|\) in \(w_\chi\). This follows from summing the character over \(W\), which vanishes outside the sector and is \(|W|\) in it. Let \(n_\chi(d)\) count the labels of a given \(d\) after quotienting by complements.

At each occupied \(d\), \(n_\chi(d)-1\) eigenvectors are orthogonal to \(w_\chi\) and unchanged. The remaining new eigenvalues are the simple, strictly interlacing roots of
\[
Q_\chi(T)=\frac1{\sum_d n_\chi(d)}\sum_d n_\chi(d)\prod_{e\ne d}(T-e),
\]
with products over the occupied levels. This is the diagonal resolvent formula for a principal compression: the full radial determinant times \(\langle w_\chi,(TI-L)^{-1}w_\chi\rangle\). In particular, if the occupied levels are known, evaluating \(Q_\chi\) at each level recovers the normalized coset counts. They are exactly the data retained by the new spectrum, not a substitute for the full code. The full labelled sector spectrum, together with \(m\) and the sector size, also recovers the coset weight enumerator: non-level eigenvalues belong to the new factor (strict interlacing), each old surviving level gives multiplicity \(n_\chi(d)-1\), and the missing singleton levels can be recovered from the secular quotient, or directly from the full sector characteristic polynomial and the known unpunctured occupied-level set. In the absence of that set, only the first, conditional recovery is needed here.

## A smaller cube embedded exactly

Take \(W\) to consist of the even-weight vectors supported on a specified set of \(r\) coordinates. Characters of \(W\) are labelled by prefixes \(a_0\in\mathbb F_2^r\) up to complement. The dual coset allows precisely the prefixes \(a_0,a_0+\boldsymbol 1_r\), and all suffixes. If \(r\) is even and \(|a_0|=r/2\), the two prefixes have equal weight and are paired by global complement. Choosing either prefix leaves the suffix unrestricted. The sector eigenvalues are then exactly
\[
(m-2(r/2+|\text{suffix}|))^2=(m-r-2|\text{suffix}|)^2
\]
with the same uniform suffix masses as the origin spectral measure in the ordinary \((m-r)\)-cube. Its new factor is **exactly edge rung \(m-r+1\)**, not an approximation to that rung. Each of the \(\binom r{r/2}/2\) balanced characters yields a separate copy.

The smallest example is two punctures at distance two: the antisymmetric sector is the smaller cube with two coordinates removed. For \(r=4\), three balanced characters each reproduce the same edge factor four dimensions lower. The remaining characters still carry their respective dual cosets and need not follow that reduction.
