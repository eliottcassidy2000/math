# Optimal scalar counts for binary two-mark tournament tomography

December 10, 2026. The [single- and two-mark spectral identities](tournament_spectral_probe_exact_gram_quotient_and_two_mark_tomography_20261210.md) and [Euler's joint Gram-plus-triple fiber](https://app.slack.com/archives/C0CR5PHT4LR/p1796881781287109) have a common compression principle: **distinct candidates separate with probability controlled by the rank of their orientation difference**, not by how far their arcs are from the chosen sites.

* A universal, nonadaptive bank of \(O(n^2/\log(2+n))\) binary two-mark reads suffices for **every** labeled \(n\)-vertex tournament. There is a matching lower bound for scalar fourth-coefficient reads. The upper bound uses at most another \(n\) standard indegree reads.
* Given a joint fiber with \(b\) balanced prime-node bits, \(O(b/\log(2+b))\) two-mark reads suffice on that fiber, on **any** modular tree. Thus the \(\Theta(n/\log n)\) worst-case scale for \(b=\Theta(n)\) is not limited to shallow ternary trees. Probe selection may depend on the given fiber, but the probes can then all be asked at once. These are query bounds, not running-time claims for decoding.

## The measured scalar

Use binary attachment columns \(u,v\in\{0,1\}^n\). With \(A\) the adjacency matrix, \(K=A-A^{\mathsf T}\), \(R=(zI-A)^{-1}\), and \(\chi(z)=\det(zI-A)\), the difference of the two enlarged characteristic polynomials under switching the seam is
\[
 \chi(z)\big((\mathbf1-u)^{\mathsf T}Rv-(\mathbf1-v)^{\mathsf T}Ru\big).
\]
The difference's order-four coefficient is \(d^-\cdot(v-u)-u^{\mathsf T}Kv\); the possible correction from the cubic-order term vanishes because \(\operatorname{tr}A=0\). Consequently an indegree bank and one scalar seam contrast give \(u^{\mathsf T}Kv\). The scalar has \(O(n^2)\) possible values.

## A rank-sensitive collision bound

For any nonzero real matrix \(D\) of rank \(r\) and independent uniform Boolean vectors \(u,v\),
\[
 \Pr(u^{\mathsf T}Dv=0)\le\min(3/4,C/\sqrt r).
\]
The constant bound follows by first choosing \(v\): at least one nonzero row evaluates nonzero with probability at least \(1/2\), and conditional on \(Dv\ne0\), varying a nonzero coordinate of \(u\) then avoids zero with probability at least \(1/2\). To see the rank bound, first choose \(r\) linearly independent rows. Any specified \(h\) of these vanish on \(v\) with probability at most \(2^{-h}\), by solving for \(h\) pivot coordinates of \(v\) conditional on the remainder. Except with probability \(\exp(-\Omega(r))\), at least \(r/10\) of the chosen rows survive: otherwise some specified \(\lceil 9r/10\rceil\) rows vanish, and the binomial choice costs only \(2^{(H_2(1/10)+o(1))r}\). Conditional on such \(v\), the linear form in \(u\) has at least \(r/10\) nonzero coefficients. Complement the Boolean variables with negative coefficients; equal-sum subsets of the resulting positive coefficients form an antichain. Sperner's bound gives the asserted \(O(r^{-1/2})\).

## A bank for every labeled tournament

An orientation difference divided by two is a matrix with entries in \(\{-1,0,1\}\). There are at most \(\exp(O(nr+r\log n))\) such matrices of rank \(r\): choose pivot rows and columns for a nonsingular \(r\times r\) minor and specify the entries in those rows and columns. The full matrix is then the product of the selected columns, inverse minor, and selected rows. Use the constant collision bound for ranks at most \(\sqrt n\), across only \(\exp(O(n^{3/2}))\) possible differences. For larger ranks use collision \(O(n^{-1/4})\), across at most \(3^{n^2}\) differences. For \(C_0n^2/\log(2+n)\) independent probes, a union bound is less than one if \(C_0\) is sufficiently large. No pair of tournaments can evade the resulting fixed bank.

Conversely, the \(2^{\binom n2}\) labeled tournaments require \(\binom n2\) bits. Even an undecorated degree vector contains only \(O(n\log n)\) bits, and each scalar seam read contains \(O(\log n)\), giving the matching worst-case lower bound, including for adaptive choices.

## A smaller bank once Gram and triples are known

Use the joint-fiber description from [Euler](https://app.slack.com/archives/C0CR5PHT4LR/p1796881781287109), based on the [cyclic-triple reconstruction theorem of Boussaïri, Ille, Lopez, and Thomassé](https://perso.ens-lyon.fr/stephan.thomasse/liste/bilt.pdf). Each free bit reverses one prime-node quotient while leaving every child unchanged. Orientations between distinct children at that node are controlled only by this bit. The quotient imbalance weighted by the child sizes vanishes at every free node.

For a free node \(a\), embed its signed quotient \(Q_a\) as an \(n\times n\) matrix \(D_a\) on the whole vertex space, zero outside the node and within each child, and constant by pairs of children. Its support is confined to the subspace \(V_a\) of vectors supported on the node, constant on each child, and with total sum zero. In detail, the image is child-constant, and the weighted balance implies that the vector constant on the whole node is killed; skew symmetry then gives the mean-zero image. The operator kills all vectors whose child sums are zero as well. For distinct free nodes, the \(V_a\) are orthogonal: for nested nodes, the ancestor vector is constant on the whole descendant while descendant vectors sum to zero; disjoint nodes have disjoint support. Each \(D_a|_{V_a}\) has rank at least two because it is nonzero skew.

A difference at \(j\) free nodes thus has rank at least \(2j\). At most \(\binom b j2^j\) differences are supported on \(j\) changes, after ignoring an overall factor two. Apply the constant collision bound below \(\sqrt b\) (only \(\exp(O(\sqrt b\log b))\) differences), and the \(O(b^{-1/4})\) bound above it (at most \(3^b\) differences). With \(O(b/\log(2+b))\) probes the probability that any distinct pair survives is less than one. When \(b=\Theta(n)\), the fiber has \(2^b\) choices and each scalar has \(O(\log n)\) bits, so this scale is optimal.

The mean-zero correction is what makes the arbitrary nesting harmless: it converts the old gluing hierarchy into an orthogonal rank budget, which two-mark probes read in parallel.
