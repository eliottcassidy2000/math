# Why the Moore triples are forced, and why cycles are the exception

This continues [the crossing/Kuratowski note](../moore_crossing_kuratowski_primitive_triples_20261202/README.md). The last triple is \(15,112,113\), not \(15,112,114\). No hypothetical graph is assumed to exist at degree 57.

## Arithmetic rigidity, not a numerical analogy

For diameter two, equality in the Moore bound gives \(n=d^2+1\), one common neighbor per nonadjacent pair, and none per adjacent pair. Hence \(A^2+A=(d-1)I+J\). On the zero-sum space let the roots be \(r\) and \(-s\), with \(s=r+1\) and \(rs=d-1\). Thus
\[
 (s+ir)^2=(r+s)+2rs\,i,\qquad
 (r+s,2rs,r^2+s^2)=(t,2d-2,2d-1),\quad t=\sqrt{4d-3}.
\]
This is the consecutive-parameter subfamily of Euclid's construction. It is primitive when \(r,s\) are integers because \(r+s\) is odd and coprime to each of \(r,s\). As in the preceding note, the vertical leg is the valency after contracting a perfect matching in the odd-degree cases, and the hypotenuse is the actual routing load per edge. The two integer lengths differ by one for a structural reason: a matched pair has \(2(d-1)\) exterior contacts, while a routed edge has \(2(d-1)\) two-edge continuations plus the direct route.

The [Hoffman–Singleton argument](https://people.orie.cornell.edu/dpw/orie6334/HoffmanS60.pdf) removes essentially all the otherwise infinite consecutive-parameter triples. If \(f,g\) are the multiplicities of \(r,-s\), the dimension and trace give \(f+g=d^2\) and \(t(f-g)=d(d-2)\). If \(t\) is irrational the two eigenvalues are algebraic conjugates, so \(f=g\), forcing \(d=2\) among positive diameter-two cases. Otherwise \(t\) is an integer and \(t\mid d(d-2)\). Since
\[
16d(d-2)=(t^2+3)(t^2-5)\equiv-15\pmod t,
\]
we must have \(t\mid15\). The divisor 1 gives \(d=1\), not diameter two. The three others, 3, 5, 15, give exactly \(d=3,7,57\). Thus these are all possible integer triples coming from the spectrum, not just three numerical analogies chosen after the fact. Spectral feasibility is weaker than actual existence.

## What is left inside the branches

With a fixed root, let \(B\) be adjacency on the \(d(d-1)\) leaves. The leaves lie in \(d\) branches of \(d-1\) sites; every pair of branches is connected by a perfect matching. The subspace of functions constant on each branch is invariant under \(B\), with quotient \(J_d-I_d\). Its orthogonal complement \(W\) consists of functions summing to zero on each branch and has dimension \(d(d-2)\). Extend such a function by zero on root and heads. The full adjacency acts there as \(B|_W\), so \(B|_W\) obeys the same quadratic \(\lambda^2+\lambda=d-1\). The branch-constant block has trace zero, as does \(B\), so \(\operatorname{tr}(B|_W)=0\).

Consequently \(W\) decomposes into the two spectral pieces of sizes
\[
\dim W_r=\frac{d(d-2)}2(1+1/t),\qquad
\dim W_{-s}=\frac{d(d-2)}2(1-1/t).
\]
In particular, their imbalance is \(d(d-2)/t\). The pairs are \((2,1),(21,14),(1672,1463)\). Equivalently each full multiplicity exceeds its leaf-only mate by exactly \(d\). At degree two \(W=0\): there is no hidden matching pattern among leaves. This is a concrete micro/macro distinction.

## Why a polygon alphabet survives

At \(d=2,D=2\) the same square identity gives the real right triple \((\sqrt5,2,3)\); it is not an integral primitive triple. The boundary pair of eigenvalues is \((\sqrt5-1)/2,-(\sqrt5+1)/2\), trace-balanced with multiplicities two and two. The complete-matching contraction is also unavailable on five vertices. The branch construction is forced: two root arms, one site per layer per arm, and one closing edge at the outer pair.

At general diameter \(D\), the same two-arm picture closes to \(C_{2D+1}\), a degree-two Moore graph. Every vertex pair has a unique shorter arc because the cycle length is odd. No branching occurs, but the length may vary. For diameter two only \(C_5\) belongs to this family. In contrast, the odd-cycle alphabet in tournaments is combinatorial: by [Grinberg–Stanley's odd-cycle formula](https://arxiv.org/abs/2307.05569) the path count is the sum of \(2^{|P|}\) over vertex-disjoint directed odd-cycle packs. A length can be marked without being isolated. For instance reverse the end edge of a transitive order on \(n\) sites. Every cycle uses that back edge and is indexed by its increasing sequence of internal vertices; the Hamiltonian directed cycle is unique, but the total number of odd cycles is \(2^{n-3}\) for \(n\ge3\). No two can be packed, so the path count is \(1+2^{n-2}\), not the isolated-cycle weight 3 (except at \(n=3\)). The cycle alphabet is common, but undirected degree-two closure can truly isolate a single letter; the tournament completion adds chords and creates more letters.
