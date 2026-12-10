# Directed triangle substitution acts by an exact path-cover operator

December 10, 2026. The [two-slot strong closure](tournament_three_singleton_closure_two_multiplicative_path_reads_20261210.md) extends to every number of labeled path slots. Under a directed-triangle substitution the whole profile obeys a three-term operator. Repeating the substitution produces a weighted ternary path model for strict tournament Hamiltonian counts.

Let \(F_m(B)\) be the count of covers of a tournament \(B\) by \(m\) ordered slots, each a directed path or empty. For \(B\ne\varnothing\), set \(F_0(B)=0\). Thus \(F_1=H\) and \(F_2\) is the earlier \(F\). For every \(m\), \(F_m(B\oplus C)=F_m(B)F_m(C)\) by restricting and concatenating each slot. Define \(C(B)\) by adding two singletons \(x,y\), with all \(B\to x\), then \(x\to y\), then all \(y\to B\). This is a strict strong tournament. **The exact operator is**
\[
 F_m(C(B))=m\bigl(F_{m+1}(B)+m F_m(B)-F_{m-1}(B)\bigr)\qquad(m\ge1).
\]
In particular \(H(C(B))=F_2(B)+H(B)\). If \(B\) is transitive of size \(n\), it immediately gives \(2^n+1\) strong paths on \(n+2\) vertices.

Proof: When \(x,y\) occupy separate slots, there are \(m(m-1)\) choices; the first slot can take a path of \(B\) only before \(x\), the second only after \(y\), giving \(m\) effective slots in total. When \(x,y\) are in the same slot (there are \(m\) choices), the order \(xy\) permits independent \(B\) runs before and after, giving \(m+1\) slots including the others. The order \(yx\) requires a nonempty \(B\) bridge between the two singletons and forbids any other \(B\) run in their slot. It gives \(F_m-F_{m-1}\). Summing these disjoint cases gives the operator.

## The repeated triangle is an exact weighted Motzkin model

Starting from one vertex, put \(T_k=C^k(\{\bullet\})\) (order \(2k+1\)), \(h_k=H(T_k)\). Define the operator \(\mathcal L\) on polynomials \(f(m)\) by the formula above, so the initial profile is \(m\). In the central-factorial basis
\[
 p_0(m)=m,\qquad p_j(m)=m\prod_{i=1}^j(m^2-i^2),
\]
the operator is tridiagonal:
\[
 \mathcal Lp_j=p_{j+1}+(j^2+6j+3)p_j+2(2j+1)j^2p_{j-1},
\]
where the last term is zero at \(j=0\). To verify, use
\[
 p_j(m+1)-p_j(m-1)=2(2j+1)m\,p_{j-1}(m)
\]
for \(j\ge1\) and \(m^2p_j=p_{j+1}+(j+1)^2p_j\); \(j=0\) follows directly. At \(m=1\) all \(p_j\) except \(p_0\) vanish. Thus \(h_k\) counts weighted nonnegative walks of length \(k\) from height 0 back to 0, with up weight 1, level weight \(j^2+6j+3\) at height \(j\), and down weight \(2(2j+1)j^2\) from height \(j\). This is an exact ternary up/level/down model, not an approximate tree analogy.

The ordinary generating function is the formal continued fraction
\[
 \sum_{k\ge0}h_k z^k
 =\cfrac{1}{1-3z-\cfrac{6z^2}{1-10z-\cfrac{40z^2}{1-19z-\cfrac{126z^2}{\ddots}}}}.
\]
The first values are \(1,3,15,123,1479,23955,496479,12725547,\ldots\). The fraction follows by decomposing an excursion into a first horizontal edge or an up–excursion–down return and a trailing excursion.

One also gets
\[
 \log h_k=2k\log k-2k\log\log k+O(k).
\]
For a path of maximum height \(j\ge1\) using \(d\ge j\) up-steps and \(d\) down-steps, its weight is at most \(C^k j^{3d+2(k-2d)}\le C^k j^{2k-j}\). There are at most \(3^k\) walks; maximizing \((2k-j)\log j\) gives the upper estimate at \(j\asymp k/\log k\). For the lower estimate use a single walk ascending to \(j=\lfloor k/\log k\rfloor\), staying \(k-2j\) times, then descending. Its weight is at least \((j!)^3 j^{2(k-2j)}\), which has the stated logarithm by the elementary factorial estimates. The all-horizontal path has weight \(3^k\) and does not affect the asymptotic.

This gives a repeatable family of exactly constructible Chan–Pak counts, not an assertion that those counts cover all sufficiently large odd integers.
