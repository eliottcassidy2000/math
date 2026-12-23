# Pass189 — reconstruct all small holes in a coarse affine-plane register
Roots: clebsch-support-extremizers-and-missing-root-completion, anchored-face-floor-copy-subcube-rigidity, deck-three-flip-four-or-seven-missing-types. Pure mathematics, generalizing pass188.

Theorem. Let C have p²-k p-ary words of length p+1, every pair agreeing exactly once (p>=2, p not necessarily prime). If binom(k,2)<p+1, then C has a unique completion to p² such words. More generally the same holds whenever some coordinate has k distinct missing symbols, each missing once.

For every coordinate j, symbol s occurs <=p, by injecting into a second coordinate. Write d_js=p-occurrence. Summed within-column pair collisions are exactly binom(p²-k,2). Expanding binom(p-d,2) and using sum_s d_js=k at every j gives
sum_(j,s) binom(d_js,2)=binom(k,2).
Thus if binom(k,2)<p+1, some coordinate has all deficits 0 or 1.

Embed each word a as a unit row vector r_a in R⊕(1-perp)^(p+1), dimension p², with first coordinate 1/p and block j equal (e_(a_j)-1/p)/sqrt(p). Two such rows are orthogonal precisely when they agree once. Define u_js = (1, block j sqrt(p)(e_s-1/p), others zero), so <r_a,u_js>=1[a_j=s]. Their Gram is p on identical symbols, 0 for different symbols in same coordinate, 1 for different coordinates. Let Q be orthogonal projection off the existing word rows. Residual q_js=Q u_js have norm²=d_js, are orthogonal within every coordinate, and between coordinates have dot 0 or 1 according as the named symbol pair is occupied or missing.

An anchor coordinate with k distinct unit deficits supplies an orthonormal basis of the k-dimensional residual space. Every residual symbol vector on any other coordinate has 0/1 coefficients in that basis; within-coordinate orthogonality and the common sum of vectors force them to partition it. Each anchor basis element consequently specifies exactly one symbol at each coordinate, hence one missing word. The corresponding normalized word row has the same inner products with every u_js as that basis element; since the probes span the ambient space, they are identical. Hence the new words are mutually orthogonal and orthogonal to all existing rows. Uniqueness follows because every completion must match the anchor deficits and cross-coordinate missing tuples.

This obtains all k up to the triangular threshold, e.g. p3 k<=3, p5 k<=3, p7 k<=4, p11 k<=5. It is a constructive exact gluing theorem using residual rank rather than searching words. Beyond that cutoff, failure of the sufficient criterion is not evidence of noncompletion. It directly instantiates Gauss's named syndrome quotient and the user's 3→5 triangle/pentagon geometry.
