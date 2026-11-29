# Three impossible receivers and a fourth feedback vertex

**PROVED with finite-exact inputs.** In the 458 two-contact unit pairs, choose any site away from the flipped arc and substitute any common nonempty tournament. Of the 51 previously surviving choices of exterior, order and sign for the prescribed \(E_{61}\pm1\) endpoints, three are impossible. Moreover any successful receiver in the entire family remains intransitive after deleting **any three** vertices. In particular this covers every strongly connected receiver with a transitive spine and three arbitrary distinguished vertices, for all orders, spine words and arcs among the distinguished vertices. [Inherited 51 cases and rank constraint](../chanpak_1755_schoenfeld_torsion_20261129/RECEIVERS.md) · [Earlier two-vertex argument](../chanpak_1755_schoenfeld_torsion_20261129/APEX.md)

## Where the cycle residues contradict the height budget

Put \(F(d)\) equal to the pair of exterior heights on a transitive receiver of order \(d\). For any receiver \(R\) of order \(n\), its target pair is \(Y=\sum_j a_j F(j)\). The coefficient \(a_j\) counts disjoint odd-cycle packings with \(j\) components, including singletons, weighted by two per nontrivial cycle. Thus \(a_n=1\) and \(a_{n-2}=2t\) for \(t\) cyclic triangles. The two positive coordinates give
\[
 t\le\min_{i=1,2}\left\lfloor\frac{Y_i-F_i(n)}{2F_i(n-2)}\right\rfloor.
\]
In a strong tournament of order \(s\), there are at least \(s-k+1\) directed cycles of each length \(3\le k\le s\). Indeed Moon's vertex-pancyclic theorem supplies a cycle of length \(s-1\) on a strong subtournament. Induct there and add a \(k\)-cycle through the omitted vertex. This also proves the floor \(s-2\) on cyclic triangles. [Moon, *On Subtournaments of a Tournament*, 1966](https://doi.org/10.4153/CMB-1966-038-7)

| Contact masks, route and site | Order | Required Hamilton-cycle congruence | Triangle ceiling | Strong triangle floor |
|---|---:|---:|---:|---:|
| 140,192; second exit, site 8 | 53 | 2 mod 4 | 37 | 51 |
| 659,670; first exit, site 11 | 41 | 3 mod 4 | 25 | 39 |
| 113,956; first exit, site 7 | 45 | 0 mod 2 | 32 | 43 |

The first two cases require a spanning cycle, hence strong connectivity, and are impossible. The third congruence allows zero spanning cycles. To close that case as well, attach to each nonsingleton strong component of size \(s\) the coefficientwise lower polynomial
\[
 L_s(q)=q^s+2\sum_{k=3,5,\ldots\le s}(s-k+1)q^{s-k+1},\qquad L_1(q)=q .
\]
These terms count individual cycles and the empty packing. Distinct strong components combine freely. For a partition \(s_1+\cdots+s_d=n\) by strong components, first subtract from the required pair the image of \(\prod_i L_{s_i}\), by replacing each \(q^j\) by \(F(j)\). The residual is nonnegative. Every residual packing uses at least one component for each odd \(s_i\) and at least two for each even \(s_i\). Its two-dimensional vector must therefore lie between the extreme slopes of the remaining \(F(j)\), for admissible \(j<n\) of parity \(n\).

Size two cannot be a strong component. Size three is also excluded in this exercise. Its cyclic automorphism fixes everything outside that component, giving a free order-three action on the Hamiltonian paths on both sides, whose heights are coprime. At order 45 the remaining 10,037 integer partitions are exhausted: 9,516 overshoot a coordinate, and the other 521 violate the slope interval. Across the original 51 cases the combined test removes exactly the three displayed above. [Exact integer check](cycles_components.py)

## How four deletions strengthen the three-vertex test

Suppose deleting three distinguished vertices leaves a transitive spine of length \(m=n-3\). Each odd cycle uses some of the distinguished vertices, in a cyclic order with ordered spine runs between them. Split the weighted packings by a partition \(\kappa=(t_1,\ldots,t_b)\) of the number \(t\) of occupied distinguished vertices. Cycle \(i\) uses \(t_i\) such vertices. A packing of deficit \(j=n-\#\mathrm{components}\) uses \(u=j-t+b\) spine sites. Denote its total weight in this type by \(x_j\). All these packings contribute \(x_jF(n-j)\) to the target.

For an upper bound on \(x_j\), distribute the \(u\) used spine sites between cycles, requiring \(u_i+t_i\) odd and at least three. Choose the sites of each cycle successively. A cycle with \(t_i>1\) admits at most \(t_i^{u_i}\) assignments of its chosen sites to its gaps. The order within a gap is forced. For \(t_i=1\), among \(M\) unassigned sites at most \(\binom M{u_i}-\binom{\lfloor M/2\rfloor}{u_i}-\binom{\lceil M/2\rceil}{u_i}\) choices meet both orientations of the distinguished vertex, as required for a cycle. Multiply by \(2^b\) and by the number of possible labeled cyclic orders, \(\binom3t\,t!/(\prod_i t_i\prod_a m_a!)\), where \(m_a\) is the multiplicity of \(a\) in \(\kappa\).

**Simultaneous deletion inequality.** Protect the two ends of each occupied spine run, or its single site when it has length one. In cycle \(i\), at least \(c_i=\max(0,u_i-2t_i)\) sites remain removable. Delete \(2d\) unprotected sites in a single operation, taking an even number in each cycle. Each surviving directed cycle has odd length at least three, has the same distinguished vertices, and keeps its original order. Consequently
\[
 D_{j,d}x_j\le I_{j,d}x_{j-2d},
\]
where valid coefficients are
\[
 D_{j,d}=\min_{(u_i)}[z^{2d}]\prod_i\sum_{e\ \mathrm{even}}\binom{c_i}e z^e,\qquad
 I_{j,d}=\binom{m-u+2d}{2d}\sum_{\substack{\sum e_i=2d\\e_i\ \mathrm{even}}}
 {2d\choose e_1,\ldots,e_b}\prod_i t_i^{e_i}.
\]
For the inverse incidence, select the new sites, distribute them to cycles, then assign them to gaps. This upper bound counts every possible restoration. The inequality weights both sides by the same \(2^b\). It holds for any fixed number of distinguished vertices with 3 replaced by that number in the initial census. Using \(d=2\) retains the possibility of deleting two sites from each of two distinct cycles in one operation.

## The last order-39 case forces a binomial shape

In the type \(\kappa=(3)\), a single odd cycle visits all three distinguished vertices. Fix their cyclic order, the empty and singleton gaps and all first/last sites of longer gaps. Let \(a\) gaps have two protected ends and \(b\) gaps have a single protected site each. Among the remaining spine sites, a vertex has \(k\) allowable gaps for insertion, precisely those for which it lies strictly between the two protected ends. Each choice is independent, since every gap sorts its assigned sites. Thus the completion polynomial for the number of additional sites is exactly \(\prod_v(1+k_v z)\) before restricting to the required parity.

For \(a>0\), each factor is the convex combination \((1-k_v/a)+ (k_v/a)(1+az)\). Consequently every completion profile is a nonnegative combination of rows
\[
  \binom N{j-2-2a-b}\,a^{j-2-2a-b},\qquad
    0\le N\le m-2a-b,
\]
restricted to even \(j\). Use zero for out-of-range binomials. The same formula covers \(a=0\) with the convention \(0^0=1\). This gives a constraint on all cycle lengths simultaneously. In the last open three-vertex case the required distribution is impossible even when the marked gaps can vary independently from one cycle to another.

The replay first discards 31 of the 51 by projecting the packing boxes along their segment normals and coordinate axes. Exact rational inequalities for two-site deletions certify 17 more in this implementation. Four-site deletions certify two more, and the binomial condition closes the last case, the 39-site receiver in chart 113,956 at site 7. To certify infeasibility, subtract the compulsory \(F(n)\), restrict the two-coordinate response to the positive ray through the required increment, and maximize its normalized first coordinate. Each mass variable can be capped at its necessary maximum for a true target and scaled into \([0,1]\). A true target has value one. Rational dual multipliers certify upper bounds strictly below one, including \(0.840348\) at order 37 and \(0.194923\) at order 39 in this chart. SciPy proposes multipliers; the checker rounds them, forms their residual vector in exact rational arithmetic, and bounds its scalar product with any box point by the sum of its positive entries. [Rational certificate verifier](cycles_feedback.py)

Run from this directory with `python3 -B cycles_components.py` and `python3 -B cycles_feedback.py`. The latter uses SciPy to discover the dual multipliers. The unrestricted 48 cases remain necessary candidates after these particular tests.

**FINITE-EXACT necessary list for a four-vertex feedback set.** Replacing \(m=n-3\) by \(m=n-4\) and running all partitions of up to four occupied distinguished vertices leaves only 17 possibilities among the 51. Thus at the other surviving unrestricted cases a receiver needs at least five feedback vertices. For the 17 the feasible-relaxation test imposes the following sizes; actual receivers at the exact target remain open.

| Contact masks | Exit | Substituted site | Remaining sizes with four distinguished vertices |
|---|---|---:|---|
| 113,956 | First | 7 | 35,37,39,41,43 |
| 320,815 | First | 11 | 35,37,39,41 |
| 336,815 | First | 11 | 35,37,39,41 |
| 659,670 | First | 11 | 35,37 |
| 1007,828 | First | 7 | 38,42 |

All five rows use the first exit. In particular the other 1755 class can lead to the prescribed pair in this substitution family only with a receiver that remains intransitive after any four vertex deletions.
