# The Moore residue 15: two local tests on the same contact permutation

This extends [the branch-transport calculation](../moore_berggren_fusion_frames_63_20261202/README.md). The statements about degree 57 are conditional on its existence.

## Three meanings of 15

In the Moore sieve, 15 is an integer obstruction: \(Q(t)=t^4-2t^2-15\) must be divisible by \(t\), so \(t\mid15\). The positive candidates beyond the degenerate 1 are \(3,5,15\). This is not a residue test in the other direction. For example \(45\equiv15\pmod{15}\), but \(45\nmid15\).

The [Ogg/Monster list](https://www.sciencedirect.com/science/article/pii/S0022314X15002048) has cardinality 15, as does [Mazur's list](https://www.numdam.org/article/PMIHES_1977__47__33_0.pdf#page=125), with 11 cyclic and 4 noncyclic groups. Those are classifications of different kinds of objects, not identifications with a Moore eigenspace. Similarly the 15 nonzero words of a four-dimensional binary kernel count the points of \(\mathrm{PG}(3,2)\) and split into five lines of three via the nonzero points on \(\mathbb F_4\)-lines in \(\mathbb F_4^2\). Here the field structure is characteristic two, not \(\mathbb Z/15\). The Ogg list happens to meet every unit class mod 15, together with the exceptional primes 3 and 5; this coverage cannot serve as a Moore sieve.

There is an exact overlap of prime supports. At degree 57 the three eigenvalues \(57,7,-8\) have differences \(50,65,15\), so the collision primes are \(2,3,5,13\), all Ogg primes. At degree 3 they are \(2,3,5\) and at degree 7 they are \(2,5\). This follows from \(d-r=r^2+1,\ d+s=s^2+1,\ r+s=t\), with \((r^2+1)(s^2+1)=d^2+1\). Ogg membership does not distinguish survival: the gaps \(7,9,11,13\) supplied by rejected triples also have only Ogg prime divisors.

## A characteristic-3/characteristic-5 test for the actual branch contacts

Use the integral direct sum \(W\) of the 57 zero-sum leaf lattices of rank 55. On this lattice the leaf adjacency \(B\) satisfies \(B^2+B=56I\). Put \(M=B+8I\); then \(M^2=15M\), and at 3 and 5 it is square-zero. Over the rationals \(M\) and \(15I-M\) have ranks 1672 and 1463. Thus the rank of the reduction of \(M\) is at most 1463 at either prime. The nonzero Smith invariants of \(M\) divide 15: \(M\) acts as 15 on the saturation of its image and hence its integral image contains 15 times that saturation.

Choose any three distinct branches and transport their labels so two matchings from the first are identities. Let \(P\) be their return permutation and \(M_3\) the restriction of the three-by-three block panel of \(M\) to the three standard 55-dimensional fibres. If \(e(P),c(P),c_5(P)\) count even cycles, all cycles, and cycles with length divisible by 5, respectively, then
\[
\operatorname{rank}_{\mathbb F_3}M_3=165-2e(P),\qquad
\operatorname{rank}_{\mathbb F_5}M_3=166-c(P)-c_5(P).
\]
The all-ones direction splits off each fibre at 3 and 5 because 56 is invertible. Eliminate the first diagonal block \(8I\). The two remaining diagonal blocks are \((63/8)I\), and the off-diagonal block is \(P-I/8\) with inverse permutation in its transpose place. Modulo 3, the remaining diagonal is zero and the off-diagonal is \(P+I\); each even cycle has one alternating kernel vector. Modulo 5 the diagonal is \(I\) and the off-diagonal is \(P-2I\). Eliminating one more block gives \(I+2(P+P^{-1})=2P^{-1}(P-I)^2\) in characteristic 5. A cycle of length \(\ell\) contributes \(\min(2,5^{v_5(\ell)})\) to the full-fibre nullity, by the multiplicity of the factor \(x-1\) in \(x^\ell-1\); subtract one for the constant direction.

There is a sharper integral panel signature. Rational Schur complements give
\[
\det M_3=\det\left(488I+P+P^{-1}\right)\big|_{\mathbf1^\perp}.
\]
For a cycle of length \(\ell\), its full-fibre factor is \(U_\ell(488)-2(-1)^\ell\), where \(U_0=2,\ U_1=x,\ U_{\ell+1}=xU_\ell-U_{\ell-1}\). Remove the constant-direction factor 490 after multiplying. In particular,
\[
v_3(\det M_3)=5e(P)+2\sum_{\ell\ {\rm even}}v_3(\ell),\qquad
v_5(\det M_3)=c(P)-1+2\sum_{\ell}v_5(\ell).
\]
Indeed, if \(u+u^{-1}=-488\), the cycle determinant equals a unit times \((u^\ell-1)^2\). At 3, \((u+1)^2/u=-486\) gives \(v_3(u+1)=5/2\), and at 5, \((u-1)^2/u=-490\) gives \(v_5(u-1)=1/2\). Both are strictly above \(1/(p-1)\), so the binomial theorem gives the valuation increment \(v_p(\ell)\) for the appropriate signed unit. At 3 odd \(\ell\) contribute zero. The constant factor has \(v_5=1,\ v_3=0\).

This is a literal joint test: returns of types \((27,29)\) and \((5,51)\) give the same mod-3 rank 165 but mod-5 ranks 164 and 163. A 56-cycle gives ranks 163 and 165, while type \((6,50)\) gives ranks 161 and 163. All rows describe permissible test permutations, not claims of realizable Moore charts. For a candidate search, compute the two readings on *the same physical matchings*, not on separately chosen reductions. This can reject assignments but does not decide existence.
