# Every codimension-two tame Plücker space is realizable, in all ranks

Let V=F_p^(r+1) with p odd, and let E be the marked inertia hyperplane. By [the tame conductor row-space theorem](https://github.com/eliottcassidy2000/math/commit/0e8553840cf0ab86ca64e6deb2a54883f07824ca), a subspace L of Λ²V is realizable precisely when its decomposable vectors span it. The four-dimensional Klein test there extends as follows.

**Theorem.** For dim V≥4 every subspace of codimension at most two is spanned by decomposable vectors. Codimension three can fail in every such dimension. Also, for any already realizable codimension-c space with dim V≥2c+2, the conductor count is exactly dim L: a decomposable row basis can be chosen whose inertia directions span E, with no extra zero-test sites. In particular the codimension-two site count is sharp without zero rows once r≥5.

## Simultaneous two-form annihilators

The codimension-two case is \(L=\operatorname{Ann}(A,B)\) for two independent alternating forms A,B. To show its decomposables span L, take any alternating form β vanishing on all of them and prove β lies in span(A,B).

There is a vector v with A(v,−),B(v,−) independent. Otherwise, whenever \(A(x,−)\ne0\), write \(B(x,−)=c_xA(x,−)\). Two independent outputs A(x,−),A(y,−) force equality of their scalars by the proportionality at x+y; pairs of dependent nonzero outputs can both be compared with an independent third output. The rank of nonzero A is at least two. If A(z,−)=0, proportionality at x+z for independent output choices x also forces B(z,−)=0. This would give B=cA, a contradiction.

Choose w,z so that the two evaluations at (v,w),(v,z) separate A and B. Subtract the unique linear combination of A,B agreeing with β at those two pairs, writing the result as β′. On any subspace of dimension at most four, β′ restricts to a linear combination of the restrictions of A,B by the four-dimensional Klein test: their common annihilator has codimension at most two there. In dimension at most three this is immediate since every bivector is decomposable.

In particular on span(v,w,z,x), for arbitrary x, that linear combination is zero by the two marked evaluations. Thus all of span(v,w,z) lies in the radical of β′. For arbitrary x,y, replace x by x+u, with u in span(w,z), to make its vector of evaluations at v nonzero. Choose w′ in span(w,z) whose evaluation vector at v is independent of it. Now span(v,x+u,y,w′) has dimension at most four. The two separating pairs (v,x+u),(v,w′) both give zero in β′, so its restriction there vanishes. Since u is radical, β′(x,y)=0, as required.

For codimension one choose any nonzero test pair for A; its span together with any other pair has dimension at most four, so the same local test gives a globally fixed scalar. Codimension zero is immediate. To see sharpness, choose a four-dimensional quotient V→V₀ and pull back the unrealizable codimension-three space from the Klein example along Λ²V→Λ²V₀. The resulting space still has codimension three. Every simple vector maps to a simple vector or zero, so they cannot span a space surjecting onto the non-Plücker span in V₀. In fact the simple-span defect is exactly one in this example: the kernel of the wedge quotient is spanned by simple vectors involving a quotient-kernel direction, and every simple output direction has simple lifts.

## Choose the inertia basis before completing the row basis

For codimension c, fix a basis \(v_1,\ldots,v_r\) of E. The star \(U_i=v_i\wedge V\) consists entirely of decomposable vectors. Its intersection \(W_i=U_i\cap L\) has codimension at most c in U_i. For any k chosen indices, their full star span has dimension \(\binom k2+k(\dim V-k)\): these are precisely the wedge basis entries with at least one selected index. Replacing each star by W_i can remove at most c dimensions per index, so
\[
 \dim\sum_{i\in I}W_i\ \ge\
 k\left(\dim V-c-\frac{k+1}{2}\right)\ \ge\ k
\]
when \(\dim V\ge2c+2\), since k≤dim V−1. The linear independent-transversal criterion (Rado) supplies one independent row in each W_i, hence a row set with all r inertia directions already independent. Extend it to a basis of L using decomposable rows, which is possible by the given realizability. Fermat's arithmetic realization then needs exactly that many real conductor sites. Fewer sites cannot span L. No assertion is made about the actual scalar comparison kernel or existence of an absolute shtuka.
