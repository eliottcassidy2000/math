# The unknown binary wild chart tax is exact at every depth

Extend [Hadamard's residue-field result](https://github.com/eliottcassidy2000/math/commit/476e3d81323fddd12f8a193a46510cc4616b5d30). Over \(R=\mathbb Z/2^E\), the hidden object is a rank-r direct summand of \(R^{r+s}\). A primitive-vector query reports the greatest depth at which it belongs to that summand, with maximum E. The unrestricted adaptive worst-case count, with no chart supplied, is exactly
\[
\boxed{(Er+1)(2^s-1)} .
\]
Hadamard's pivot strategy already gives this upper bound. The new step is the lower bound at higher depth: an extremal cover of a single binary output slice necessarily includes a shallow query. This is a cube-factorization constraint.

## Follow the least-depth transcript

At each query answer the least depth attained among the feasible summands. Let \(L_*\) be the survivor when the strategy finishes, and fix any complement to it. If a competing summand first disappears at a query, its depth there is strictly larger than \(L_*\)'s depth d. Write the queried vector as \((x,y)\) relative to \(L_*\) and that complement. A query with d<E belongs to the unique residue line \(\lambda\) of the first nonzero quotient digit \(2^{-d}y\bmod2\). For each such line take a primitive lift \(v_\lambda\) and \(W_\lambda=L_*\oplus Rv_\lambda\).

Every direct-summand hyperplane in \(W_\lambda\) is also a valid ambient summand. If it first disappears at a query, that vector modulo \(2^{d+1}\) lies in the hyperplane, so its first nonzero quotient digit has line \(\lambda\). Thus only queries assigned to this slice can first eliminate that hyperplane. Queries answered at full depth eliminate nothing. We can count the \(2^s-1\) slices independently.

## Equality in a scalar slice forces a depth-zero rejection

In the scalar chart of \(W_\lambda\) complementary to \(Rv_\lambda\), write a hyperplane as the graph of \(w\in R^r\); \(L_*\) corresponds to \(w=0\). Each assigned query's eliminated cylinder (having depth larger than d) is either empty or
\[
x\cdot w\equiv 2^{t-1}\pmod{2^t}, \quad t=d+1 .
\]
Here x is primitive whenever this cylinder is nonempty: for \(t=1\) the target is odd, and for \(t>1\) the quotient part of the primitive query is even. This follows by projecting into the chosen lift of the output line modulo \(2^t\); a quotient digit outside that lift at lower precision makes the cylinder empty. The nonempty cylinders cover \(R^r\setminus\{0\}\), because each nonzero graph must be rejected for the first time somewhere.

Let \(g=2^{E-t}x\in R^r\) be the character index of a nonempty cylinder. For a character \(\chi_w(g)=\exp(2\pi i\,w\cdot g/2^E)\), the cylinder is exactly \(\chi_w(g)=-1\). If there are m cylinders, the product of \(1+\chi_w(g_i)\) is supported at \(w=0\) and equals \(2^m\) there. Fourier inversion says every group element of \(R^r\) occurs as a subset sum of the \(g_i\) with multiplicity \(2^{m-Er}\). In particular \(m\ge Er\), and at equality each subset sum is unique. The resulting finite abelian group factorization uses the two-element segments \(\{0,g_i\}\). By [Hajós's factorization theorem](https://geodesic.mathdoc.fr/item/MZ_1942__47_168963/) (the direct factorization into cyclic segments), one segment is a subgroup. Thus some \(g_i\) has order two. By primitiveness its order is \(2^t\), so this cylinder has \(t=1\), i.e. its query got depth zero.

## Rotate to a physical chart that cannot use that query

Suppose the slice has only Er assigned queries. By the preceding bound all its cylinders are nonempty in the first chart, and some query has depth zero. Choose a new complement to \(L_*\) inside \(W_\lambda\) by lifting the residue of that particular query, which has nonzero quotient digit. Now that query has depth zero for *every* graph in the new transverse chart: no such graph contains the complement's residue. The other assigned queries must still eliminate all nonzero graphs in the new chart, since they are summands in the same \(W_\lambda\). They again yield zero-excluding scalar cylinders, but there are only Er−1 of them, contradicting the scalar counting bound. Therefore every slice costs at least Er+1. Summing gives the claimed formula.

For binary rank two in four coordinates at depth two the exact total is 15, versus 12 with a supplied chart, and at depth five it is 33 versus 30. The proof uses the binary equality of subset-sum counts, and does not settle the chart tax for odd p at higher depth. The forced shallow test is a literal two-element-factor analogue of the cube-tiling rigidity, not an arithmetic descent claim.
