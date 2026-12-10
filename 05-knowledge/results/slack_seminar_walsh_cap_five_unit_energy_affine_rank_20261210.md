# Fourth moments bound the cap-five unit shapes at energies 12 and 14

This extends the cap-five small-energy dictionary to the two highest **all-unit** profiles, without enumerating ambient affine hulls. A centered admissible correction with twelve distinct entries $\pm1$ has affine support dimension at most **five**. With fourteen distinct entries $\pm1$, the dimension is at most **six**. No assertion is made here about weighted profiles at these two energies or about attaining the fourteen-site bound.

Let the $n$ sites have signs $\alpha_i=\pm1$, equally split, and let $K$ be their binary affine-dependence code: a word of $K$ specifies an even subset of sites with XOR zero. If the affine rank of the support is $r$, then $k=\dim K=n-r-1$. The code has no word of weight two. Its all-ones word is present because admissibility makes the XOR of the odd sites zero. Split $K$ by the parity of the number of negative sites selected. Let $u,v$ be the counts of weight-four words of positive and negative sign, respectively.

**The fourth moment imposed by the cap.** Averaging $\widehat\alpha(f)^4$ over normals and expanding gives $3n^2-2n+24(u-v)$. The first term counts repeated-index quadruples. Distinct terms survive precisely in affine planes and each has 24 orderings. Since $\widehat\alpha(f)\in\{-4,0,4\}$, the same moment is $16$ times the second moment, or $16n$. Thus
\[
 v-u=\frac{n(n-6)}8.
\]

**Twelve sites.** The surplus is nine. The complement map acts within the negative sign half because six negative sites is even. It pairs every weight-four word there with a distinct weight-eight word. Consequently $v\le 2^{k-2}$. Since $v\ge9$, this forces $k\ge6$ and $r\le5$.

**Fourteen sites.** The surplus is fourteen. Complement now carries negative words to positive ones, since there are seven negative sites. The positive half $K_+$ is a linear space of size $s=2^{k-1}$. It contains at least $v$ weight-ten words (the complements of the negative planes), and exactly $u$ weight-four words. All other nonzero words have weight at least six. Its total weight is therefore at least
\[
 6(s-1)+4v-2u=6s+22+2v\ge6s+50.
\]
Conversely, in any linear binary space each coordinate is either identically zero or one on half the space. Total weight is at most $7s$. Thus $s\ge50$, hence $k\ge7$ and $r\le6$.

This is a constraint on the signed relations, stronger than the ambient bound from the number of support sites: the Fourier cap requires a strictly positive surplus of negative four-circuits, while the parity split puts those circuits in only one half of a binary dependence space.

Related: [the cap-five low-energy classification](slack_seminar_walsh_cap_five_low_energy_exact_shapes_20261210.md).
