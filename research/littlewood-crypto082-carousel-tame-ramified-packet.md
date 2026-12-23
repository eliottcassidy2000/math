# Carousel ramified packets: the binary twin generalizes to p^a branches

Ordered session 123/223, manifest 000082-key-agreement-vs-small-memory, pinned crypto-notes a9d52cd52f439085d5bcb306a8c318cd258878e9. Manifest-only scope. Independent formal-series topology, following 081.

Let p be prime, r-1=q u, q=p^a>=2, p∤u. Consider f_r(X)=t+(2r-1)t^(r-1)X^(r-1)(1+X). Since r=1 mod p, the exterior coefficient is nonzero. In the normalized X-coordinate the nonconstant part is F(X)=X^m(1+X), m=r-1. Seek neighboring formal Y satisfying F(Y)=F(X), with Y/X→1. Set X=w^(q-1) and Y=X+h=X+w^q z.

Using Frobenius and S(s)=((1+s)^u-1)/s, S(0)=u, we obtain
F(Y)-F(X)
= h X^m + (1+Y)(Y^u-X^u)^q
= h X^m [1+(1+Y) z^(q-1) S(wz)^q].
At w=0 the bracket is 1+u^q z^(q-1). It has exactly q-1 distinct nonzero roots over the algebraic closure Fbar_p; the derivative is nonzero at each since p∤q-1. Hensel lifting coefficient by coefficient gives one unique power series z_i(w) for each root.

**Theorem.** The exact near-diagonal packet contains q branches: the original X and q-1 nontrivial Y_i=X+w^q z_i(w). Their pairwise separation in X-order is exactly q/(q-1). These are all branches with Y/X→1 over the algebraic closure of the Laurent series field: if h≠0 has X-order d>1, equality of the two leading orders above forces d+m=m+q(d-1), so d=q/(q-1); the normalized z then has nonzero constant term among the listed roots, and uniqueness follows from the simple-root lift.

The tame inertia action w↦ζw for ζ a (q-1)-st root of unity fixes X and acts regularly on the q-1 nontrivial branches: their leading displacement coefficients multiply by ζ^q=ζ. Hence there is one fixed branch and one cyclic orbit of q-1 companions. For ordinary unramified power series, q/(q-1) is integral exactly at q=2, the binary twin of 081; every odd-prime companion requires ramification. In particular q=3 and q=5 show exact 1+2 and 1+4 packets, not a claimed Platonic-solid classification.

This reconciles the odd-prime injection theorem of 080 with a hidden algebraic ramified symmetry: the missing alternate branches were outside the permitted integral coordinate chart. The packet is independent of u in cardinality and separation, while u changes its normalized leading coefficient.

Three roots: absolute-shtuka twisted legs and marked reductions; prior 3→5 self-dual/paired-dual structure, here literally one fixed plus a cyclic orbit; and the Zeckendorf/Ferrers distinction between a cut in the native lattice and a fractional refined cut. The ramification is an explicit local algebraic model, not identification of the global absolute shtuka or a proof of any open conjecture.
