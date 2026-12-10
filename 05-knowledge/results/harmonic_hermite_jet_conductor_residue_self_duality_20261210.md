# The marked jet overlap has an exact conductor and a self-dual pairing

The [principal-part decoder](https://github.com/eliottcassidy2000/math/commit/fd9dc2f479a7bd1eea4e1f16d282dab568036d74) computes the last Smith slot by reading one mark per local coefficient. The underlying overlap admits an integral duality: the product chart modulo its conductor has a perfect residue pairing, and the global polynomial chart is its own annihilator. The two complementary finite modules have exactly the same Smith orders. This is a concrete local gluing model in which the trace is forced by the marked polynomial.

Let O be any DVR with fraction field K. For distinct integral nodes a_i and positive lengths r_i put f_i=(X-a_i)^(r_i), P=product f_i, P_i=P/f_i. Write
```
A = O[X]/P,       B = product_i O[X]/f_i,
E:A -> B          (the Hasse interpolation embedding).
g_i = P_i mod f_i, g=(g_i)_i.
```
We identify A with its image. The conductor, meaning the largest B-ideal contained in A, is exactly C=gB. Thus there is an exact sequence
```
0 -> A/C -> B/C -> B/A -> 0.
```
With its canonical residue pairing on B/C, the first term is its own orthogonal complement, and A/C is canonically the K/O-dual of B/A.

## Exact conductor

An element supported only at i can extend from A only if its representing polynomial is divisible by every other f_h. Over K their product P_i divides it, and since P_i is monic, integral division shows that the quotient is integral as well. Its local entry is therefore a multiple of g_i. Conversely any such multiple extends by the corresponding multiple of P_i on the global chart. A B-ideal is a product of its separate supported coordinate ideals, proving C=gB.

## The forced pairing

Define L_A by the top coefficient of the degree-less-than-deg(P) representative, and L_i by the coefficient of (X-a_i)^(r_i-1). The pairings L_A(ff') on A and sum_i L_i(b_i b_i') on B are integral and unimodular: in each monic polynomial basis the coefficient Gram matrix has zero entries where the two degrees sum to less than the top degree, and ones where they sum to the top degree.

The coefficient of X^(-1) at infinity of f/P is L_A(f). Computing it from the partial fractions gives
```
L_A(f) = sum_i L_i(f_i_local / g_i)
```
over K, with f_i_local the i-th chart value of f. (This use of the top coefficient does not require derivative factorials or good characteristic.) It follows that the adjoint E^* with respect to the two integral pairings is exactly E^(-1) composed with multiplication by g. In particular the conductor embedding into A has the transposed Hasse matrix up to integral unimodular changes of basis, so A/C and B/A have identical Smith profiles integrally.

On B/C use the linking pairing beta(b,b')=sum_i L_i(b_i b_i'/g_i) modulo O. Because the B-pairing is unimodular, its radical on B before quotienting is exactly gB; after quotienting it is perfect. On A the rational pairing in beta reduces to L_A, which is already unimodular. Hence a point of B pairing integrally with all of A belongs to A: A/C is exactly its own annihilator. This gives the stated canonical complementary duality and shows that length(B/C) is twice length(B/A). It does not split the sequence or imply a termwise doubling of the Smith factors of the composite.

## A same-frame interpretation

The largest Smith order of the gluing is the least t with pi^t B contained in A, where pi is a uniformizer. Since pi^t B is itself a B-ideal, this is equivalent to pi^t B contained in the conductor gB. Thus the top order can also be read by asking just for each inverse g_i^(-1) to clear integrally at that precision, giving the previous principal-part formula in the same chart. For two equal jets the inverse is a truncated negative binomial expansion; for many nodes it records exactly the cofactor combinations that a bare valuation tree can miss.

This is a local model of integral comparison and duality, not a global arithmetic comparison object. It retains the named ideal, the trace readout, and the actual complementary defect without treating them as synonymous with the norm or determinant.
