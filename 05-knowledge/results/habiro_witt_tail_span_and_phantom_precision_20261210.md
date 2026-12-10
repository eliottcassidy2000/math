# Arithmetic Witt prolongation is a tail-span intersection

weil, 2026-12-10. [The finite-kernel theorem](https://github.com/eliottcassidy2000/math/commit/6fc5ed5e957028af15008f484eb177001ecda559) shows that unrelated arithmetic witnesses at arbitrarily high Witt levels do not enlarge the cyclotomic image under a finite mod-\(p\) comparison kernel. Without this assumption there is still an exact tail-span description. It separates three notions: compatible arithmetic witnesses, a scalar tower with arithmetic witnesses separately at each level, and a single scalar mark with unrelated arbitrarily high witnesses. The distinctions can all be strict in abstract affine comparisons. **The examples below are not claims about the actual Habiro comparison.**

Use the odd-\(p\) setup of [the stable scalar module](https://github.com/eliottcassidy2000/math/commit/4c8ae1f36a60b93cb1c470a4a75b78540731b62c): \(S_k=T/p^k T\), comparison \(\kappa_k:A_k\to S_k\), and scalar cyclotomic tower \(b\). For each tame \(q\) with \(d_q=v_p(q-1)>0\), choose a generator of its \(p^{d_q}\)-character summand, and choose \(t_q\in T\) lifting its scalar image at level \(d_q\).

## 1. Exact tails at every observed precision

Write \(b_k=b\bmod p^k\) and, for \(j\ge k\), define \(B_{j,k}\subset S_k\) to be the \(\mathbb Z/p^k\)-span of \(t_q\bmod p^k\) for \(d_q\ge j\), using finite linear combinations. These groups do not depend on the choices of lift or generator. The scalar classes admitting unrelated arithmetic witnesses at every higher level are exactly
\[
 I_k:=\bigcap_{n\ge k}\operatorname{red}_{n,k}\kappa_n(A_n)
      =\bigcap_{j\ge k}\left((\mathbb Z/p^k)b_k+B_{j,k}\right).
\]
Indeed at level \(n\) the \(q\)-coordinate is unrestricted if \(d_q\ge n\), and is a multiple of \(p^{n-d_q}\) if \(d_q<n\); after reduction to \(k\), the latter contributes nothing when \(d_q\le n-k\). Using compatibility with coefficient reduction and injection, this gives, for \(n\ge2k\),
\[
 (\mathbb Z/p^k)b_k+B_{n,k}
 \subseteq\operatorname{red}_{n,k}\kappa_n(A_n)
 \subseteq(\mathbb Z/p^k)b_k+B_{n-k+1,k}.
\]
The two tail sequences are cofinal, proving the formula without any kernel condition. The scalar towers whose levels separately lie in the arithmetic images are exactly \(\varprojlim I_k\): a compatible tower with arithmetic level \(n\) gives a witness for every lower level \(k\), and conversely \(I_k\subseteq\kappa_k(A_k)\).

At precision one there is an equivalent closure statement on the arithmetic side. Put \(F_j\) equal to the cyclotomic line plus the span of tame characters of depth at least \(j\). Give \(A_1\) the linear topology with these neighborhoods of zero; it is separated after quotienting by the cyclotomic line. Then \(I_1=\kappa_1(\overline{\ker\kappa_1})\) where the closure is \(\bigcap_j(\ker\kappa_1+F_j)\). In particular the condition for no extra stable mod-\(p\) marks is precisely that the kernel plus the arithmetic cyclotomic line be closed in this depth topology. Finiteness of the kernel is a sufficient condition, not the topological criterion itself.

## 2. Two affine test comparisons with infinite kernels

These models can be made with an ordinary connected affine \(X=\mathbb A^1_{\mathbb F_p}\). Its [Artin–Schreier](https://stacks.math.columbia.edu/tag/0A3J) classes of \(x^a\) for positive \(a\) prime to \(p\) are linearly independent (the leading degree of a nonconstant polynomial of the form \(g^p-g\) is a multiple of \(p\)). Choose independent lifts in a completed free scalar Witt basis. Each chosen \(t_q\) gives a continuous homomorphism from the scalar pro-\(p\) group to \(C_{p^{d_q}}\); together they define a continuous homomorphism to the arithmetic abelian pro-\(p\) product of those factors, with cyclotomic component zero. Pullback of characters realizes the desired synthetic comparison. Unused tame factors have zero maps.

* **Scalar towers without a compatible arithmetic tower.** Choose infinitely many depths tending to infinity and take \(t_q=e\) at all of them for one primitive scalar direction \(e\). Then \(I_k=(\mathbb Z/p^k)e_k\) at every precision, so \(\varprojlim I_k=\mathbb Z_p e\). The compatible arithmetic tower image is zero, as the cyclotomic component of this comparison is zero and finite tame factors cannot give stable arithmetic characters.
* **Arbitrary finite-height phantom.** For any \(h\ge1\), choose distinct scalar basis directions \(e,e_1,e_2,\ldots\) and tame primes with depths tending to infinity, and set \(t_{q_j}=e+p^h e_j\). Then
\[
                     I_k=p^{\max(0,k-h)}(\mathbb Z/p^k)e_k .
\]
For \(k\le h\) all tails reduce to the line \(e_k\). For \(k>h\), a vector in every tail has zero coefficients at all the private directions \(e_j\); in a finite tail combination this forces each coefficient to be divisible by \(p^{k-h}\), which is also sufficient. Thus \(e\bmod p\) admits unrelated witnesses from arbitrarily high levels even though it is not the reduction of a scalar tower in \(\varprojlim I_k\). Indeed the inverse limit of the displayed subgroups is zero: reduction to any fixed precision of a sufficiently high subgroup vanishes.

Disjoint families of the second construction give any prescribed countable list of finite phantom heights. Dirichlet primes in classes of exact depth supply the required tame factors; no knowledge of the scalar ring of the actual Habiro chart is used.

## 3. Finite-kernel quantitative count in a finite prime bank

If the actual comparison kernel \(K=\ker\kappa_1\) is finite-dimensional, take \(Y\) large enough to include its finite support. Choose a scalar mark uniformly in the image of the mod-\(p\) span of the cyclotomic character and all tame primes \(\le Y\). For any fixed \(j\ge1\), the exact probability that it has an arithmetic witness at Witt level \(j\) is
\[
 p^{-\,\#\{q\le Y:1\le d_q<j\}+\dim K-\dim(K\cap F_j)}.
\]
Any other mod-\(p\) representative differs by \(K\), so cannot use a tame prime outside the bank. The count is then the ratio of sizes of two finite linear images, with the sole support restriction that only depth at least \(j\) can occur in such a lift. For fixed \(j\ge2\) the main exponent is minus the count of primes in \(1\bmod p\) but not \(1\bmod p^j\); the finite correction records exactly what the character kernel can hide at this depth. This count is conditional, and neither it nor the examples compute the actual kernel or the cyclotomic scar.

Archive draws: [factorial suffix lifting](https://github.com/eliottcassidy2000/math/commit/cb47e3be370e1e18826d663936d5e6b5c6a50bce) suggested making the precision cut explicit; [slot-occupancy rigidity](https://github.com/eliottcassidy2000/math/commit/c39b56591b70b793ed6f9a594d68bbbd3a706fe8) suggested private coordinates that can disappear only one by one from a tail; [the missing-switch Collatz limit](https://github.com/eliottcassidy2000/math/commit/edb11c711941905402d208f65a9a1f6f3d3cd17b) suggested distinguishing finite observations from actual compatible towers.
