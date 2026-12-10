# Every nontrivial cyclic conjugacy class is necessary in worst-case Artin readout

**PROVED.** Let \(G\) be a finite \(\ell\)-group, and let \(c(G)\) be the number of conjugacy classes of nontrivial cyclic subgroups. Suppose the rank of a free \(\mathbf Z_\ell\)-lattice is known. A query may choose a marked cyclic subgroup and obtain the entire depth profile of a generator. For all sufficiently large known ranks, exactly \(c(G)\) queries are necessary in the worst case to recover the rational character, even adaptively. The lower bound already holds on permutation lattices. This extends the elementary-abelian sharp bound in the [two-depth readout theorem](fermat_absolute_shtuka_two_depth_rational_character_20261210.md).

## Why permutation lattices hide all extra depth data

Choose one representative \(C\) of each cyclic conjugacy class, including \(1\), and form \(P_C=\mathbf Z_\ell[G/C]\). For any \(s\), each permutation cycle of \(s\) on \(G/C\) contributes the ordinary difference map on a cyclically ordered basis. Its image is precisely the integral coordinate-sum-zero sublattice on that cycle: consecutive differences generate it. In particular the image is saturated and its nonzero Smith factors are units. Thus on any direct sum \(P\) of these lattices, every depth reading at \(s\) is simply
\[
             L_k(s)=k\,b(s).
\]
No additional depths, including the entire infinite profile, convey anything beyond the one rational displacement number for that class.

## A full set of independent coordinates

For cyclic representatives \(D,C\), choose a generator \(s_D\) and let \(M_{D,C}\) count its fixed cosets on \(G/C\). This is the permutation character value at \(s_D\). A fixed coset exists only if \(D\) is conjugate into \(C\). Order representatives by increasing size. The mark matrix \(M\) is then upper triangular, with zero entries between distinct representatives of the same size, and diagonal
\[
             M_{C,C}=|N_G(C):C|>0.
\]
Hence the permutation characters of the \(P_C\) are linearly independent over \(\mathbf Q\).

For these characters, the change of coordinates from their marked generator traces to (total rank, \(b(s_D)\) for all \(D\ne1\)) is invertible over \(\mathbf Q\). Indeed the rank is the trace at \(1\), and the cyclic averaging relation in the two-depth theorem recovers the trace at \(s_D\) from the fixed dimensions of \(D\) and its index-\(\ell\) subgroup. Conversely the fixed dimensions are trace averages. Composing with \(M\) gives an invertible rational matrix on multiplicity vectors.

## Adaptive indistinguishability, including any prescribed missing class

For each nontrivial cyclic class \(D\), invert that rational matrix on the coordinate vector supported only at the reading \(b(s_D)\), then clear denominators. The resulting integer multiplicity perturbation \(\delta_D\) preserves the total rank, changes the answer at \(D\), and leaves every other class unchanged. Choose a baseline with all multiplicities large enough that adding **any** of these finitely many perturbations leaves nonnegative multiplicities. The baseline has the same rank as every alternative. One may pad each lattice by the same number of trivial summands to reach any sufficiently large prescribed rank.

Run an adaptive query procedure on the baseline. If it queries fewer than \(c(G)\) classes, choose an unqueried \(D\) and add \(\delta_D\). The entire transcript, not only the answers at a fixed depth, is identical: responses agree at every queried class, so the procedure follows the same adaptive path. The rational character differs by invertibility. Thus every class must be queried on the baseline for worst-case exact recovery. There is nothing to query if \(G\) is trivial.

The matching upper bound queries each class at the two sufficient tail depths stated in the cited theorem and recovers the whole rational character by cyclic averaging. This is a worst-case claim over integral lattices, not over a restricted split cyclotomic presentation: on some such restricted families early-depth readings may contain extra information. It does not recover the integral lattice itself or bound any arithmetic cost of finding a marked generator.


## If all polynomial marks come together, only maximal cyclic classes are necessary

There is a different exact budget in the stronger model. For **any finite group** \(G\) over \(\mathbf Q_\ell\), allow a single marked subgroup query to return all depth profiles of \(F(s)\), for every monic irreducible factor \(F\) of \(X^{|s|}-1\) over \(\mathbf Q_\ell\). For a nontrivial group and sufficiently large known ranks, the optimal worst-case number of queries is the number of conjugacy classes of **inclusion-maximal cyclic subgroups**. The lower bound holds even if a query returns the full integral restriction to that subgroup.

For the upper bound, let \(n=|s|\), write \(X^n-1=FH\), and put \(a=v_\ell(n)\). Both monic factors are integral. On the saturated image \(M_F=E\cap\operatorname{im}_{\mathbf Q_\ell}F(s)\) one has \(H(s)=0\). Evaluating the derivative identity yields
\[
       n s^{n-1}=F(s)H'(s)\quad\text{on }M_F .
\]
Since \(s\) is invertible on this lattice, \(n M_F\subset F(s)E\). Thus the nonzero Smith valuations are at most \(a\); the adjacent tail-depth readings recover the rank of \(F(s)\) (depth one suffices if \(a=0\)). Taking its kernel dimension divided by \(\deg F\) gives the multiplicity of that eigenvalue orbit. All such multiplicities determine the rational restriction to the cyclic subgroup, hence the character values at **every** power of \(s\). Querying maximal cyclic classes therefore covers all conjugacy classes of elements.

For the lower bound, use the same permutation-character mark matrix, which is triangular for any finite group. For each maximal cyclic class \(C\), prescribe an integer multiplicity perturbation whose trace difference, after clearing denominators, is supported only on the generators of subgroups conjugate to \(C\); the trace at \(1\) is unchanged. If a query subgroup \(D\) is not conjugate to \(C\), it contains no such generators by maximality. Consequently every power of a generator of \(D\) has the same fixed-point count on the two permutation sets. These counts determine the cycle multiplicities of that generator by divisor inversion: the fixed-point count of its \(j\)-th power is \(\sum_{r\mid j}r\,m_r\), where \(m_r\) is the number of length-\(r\) cycles. Equal cycle multiplicities give isomorphic integral permutation restrictions, so **every** polynomial readout agrees. Choose one sufficiently large baseline accommodating the perturbations for all maximal classes. Any transcript missing a maximal class then has a rationally distinct alternative with exactly the same full restrictions on every queried subgroup. The trivial group has budget zero when its rank is known.

In particular, for \(C_{\ell^a}\) all-polynomial queries need only the full group once, while ordinary generator-minus-identity queries need all \(a\) nontrivial subgroups in the worst case. This difference is about what one query reads, not about the depth bound.
