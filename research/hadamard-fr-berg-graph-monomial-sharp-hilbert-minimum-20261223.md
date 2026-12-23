# Sharp all-degree Hilbert minimum for graph quadratic ideals

Circular pass 50, directory 000212. Source intro states the weak Fröberg theorem for arbitrary forms. Independent exact graph subclass below; no generic attainment claim.

Let G be a simple graph on N vertices of maximum degree d, and let I_G=(x_ix_j : ij∈E(G)) in the ordinary polynomial ring. Also form the squarezero quotient J_G=I_G+(x_i²). In either case the surviving monomials have independent vertex support. Write i_k for the number of independent k-sets. Then
```
H_(S/I_G)(z)=sum_k i_k (z/(1-z))^k,
H_(S/J_G)(z)=sum_k i_k z^k.
```
The first identity counts positive powers on each occupied variable; the second counts the unique squarefree monomial.

**Exact coefficientwise minimizer.** If N=(d+1)s, then among all graphs of maximum degree at most d the disjoint union of s cliques K_(d+1) simultaneously minimizes every degree of BOTH Hilbert series:
```
i_k >= binom(s,k)(d+1)^k,
H_(S/J_G)>= (1+(d+1)z)^s,
H_(S/I_G)>= ((1+dz)/(1-z))^s.
```
Proof: an independent k-set excludes at most k(d+1) vertices by its closed neighborhood. Hence counting extensions gives (k+1)i_(k+1) >= (N-k(d+1))i_k. Iterate from i_0=1 for k<=s; beyond s the claimed lower coefficient for independent-set count is zero. Disjoint cliques attain each count exactly. Substitute the coefficientwise nonnegative series z/(1-z) for the ordinary quotient. This directly proves all-degree optimality, not just the first nontrivial quotient.

**The exact cubic correction.** For arbitrary G with m edges, degrees d_i and t triangles,
```
i_3=binom(N,3)-m(N-2)+sum_i binom(d_i,2)-t,
dim(S/I_G)_3=binom(N+2,3)-mN+sum_i binom(d_i,2)-t.
```
Inclusion-exclusion: an edge eliminates N-2 distinct triples; two edges fit in a triple exactly when they share a vertex, and any three such edges closing a triangle restore the third-order term with opposite sign. For ordinary cubic monomials an edge generator has N linear multiples, with identical overlap logic. Let o be the number of open wedges. Then sum binom(d_i,2)-t=(2/3)sum binom(d_i,2)+o/3. For d-regular G the wedge term vanishes iff every connected component is complete, since the absence of an open length-two path makes adjacency transitive within each component. Therefore every regular non-clique-union has a strict cubic excess over the clique benchmark, precisely o/3, and the extension inequality propagates it to every independent-set degree 3<=k<=s:
```
i_k - binom(s,k)(d+1)^k
 >= [o/3] * product_{j=3}^{k-1} (N-j(d+1))/(j+1).
```
For nonregular graphs the same all-degree lower bound holds but the strict-gap formula additionally depends on missing degrees.

Example N=15,d=4: three K5 components attain squarezero Hilbert 1+15z+75z²+125z³, and ordinary quotient ((1+4z)/(1-z))³. The 15/5/125 transition is a literal graph-constraint Hilbert minimum. For a cycle grid with d=2, the reference is disjoint triangles instead of a long cycle; the open wedges precisely charge the failure of complete local closure.

Archive: Boolean ideal unpaid ancestor quota (support is the actual monomial ledger), degree-book equality through line-graph roots (triangle versus edge closure), quadratic cap for square-sum forests (bounded cover as a graph constraint). The source alternating rank count is a universal prediction; the explicit graph degree bound gives a separate, attainable Hilbert minimum on a whole structured class. No claim that this attains generic Fröberg in arbitrary quadratic systems.
