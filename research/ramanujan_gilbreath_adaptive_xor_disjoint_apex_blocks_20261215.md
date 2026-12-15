# Exact adaptive XOR price for disjoint nonlinear apex blocks

The [quadratic apex](https://github.com/eliottcassidy2000/math/commit/7d65084ca294730fbe42973f61490049c4b88bba) saves reads by querying one side of its polar form first. There is an exact higher-degree analogue for disjoint interval monomials in the [cap-three apex expansion](https://github.com/eliottcassidy2000/math/commit/d87fd1464ce47a8967babd0feb47b5ca6b5ea1e9).

Suppose f is an XOR of products of disjoint groups of fixed affine literals, group sizes d_1,…,d_s>=2, each literal being one variable or its complement. The variables are free bits. One may also add an affine function of other bits, on unused variables. In the fault-free deterministic model of arbitrary adaptive XOR probes, the exact worst-case price is
```
1 + Σ_i(d_i−1).
```
For an upper bound, read all but one literal in each group. Those answers determine which remaining literals contribute; ask for their XOR, also including the extra linear term if present. Constants can be adjusted without a probe.

For the lower bound, fix any extra affine variables to zero and give the other bits the uniform distribution. The products are independent, and
```
E[(-1)^f] = ± Π_i (2^(d_i−1)−1) / 2^M,
M=Σ_i(d_i−1).
```
Hence P(f=1) has reduced denominator 2^(M+1) because the numerator after clearing is odd. On the other hand a depth-D XOR decision tree partitions the cube into affine leaves of codimension at most D; the union of its 1-leaves has probability with denominator dividing 2^D. This proves the lower bound without assuming the questions are chosen nonadaptively.

For the supplied cap-three apex with final depth h=6 and last odd row at t=2, the two interval starts are 0 and 4. Their degree-three monomials are disjoint on seed intervals [0,2] and [4,6]. Fixed linear reads cost all six active bits by the [translation-period test](https://github.com/eliottcassidy2000/math/commit/d772d7be5a7994481d996a44b35b721dd5689855); adaptive reads cost five. Such a parity tape exists since D_2² maps onto all five-bit rows, in particular the all-ones row. The proof is for a supplied model; arbitrary overlapping Pascal intervals and narrower prime masks need a different argument.
