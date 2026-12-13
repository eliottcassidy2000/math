# Equal cut ranks, distinct entropy: exact three-block ordering and unbounded amplification

Use the [masked multiplication rate](https://github.com/eliottcassidy2000/math/commit/1b7311c338371de6ee08ce3bffadd3166c68a303) for symmetric block widths x_i: at inner size j, the cut ranks are (j sum x_i,j sum x_i,S) with S=sum x_i^2, and the two-error spectral rate is log_2(jS)+(1/2)H_2(x_i^2/S). This calculation accepts that preprint-based local rate as input and does not assert a global arithmetic theorem.

## Three blocks: product orders every equal-cut pair

Let three positive widths have fixed sum and fixed sum of squares. Their elementary symmetric functions e_1,e_2 are then fixed. Write e_3 for their product and x_i for the ordered roots of X^3-e_1 X^2+e_2 X-e_3. If the roots are distinct,

    d/de_3 sum_i f(x_i) = sum_i f'(x_i) / product_(h!=i)(x_i-x_h)
                       = the second divided difference of f' at the roots.

For f(x)=x^2 ln(x^2), f'''(x)=4/x>0, so the expression is strictly positive. The interval between any two feasible values of e_3 stays feasible: the two critical points of the cubic do not move, and the condition on their heights is a pair of linear inequalities in e_3. The roots remain positive: they start positive and none can cross zero while e_3>0. Continuity covers repeated roots at the endpoints. Each ordered root is monotone between them by its implicit derivative, so if the six endpoint widths lie in [l,u], every intermediate root does too. The divided difference lies between 2/u and 2/l.

Therefore larger product means strictly **smaller** masked multiplication entropy and rate, and if the products differ by D, the rate gap lies between D/(u*S*ln 2) and D/(l*S*ln 2). Equal rate can occur only for the identical unordered width triple. The 33-cell pair (1,4,4) versus (2,2,5) is the first positive integer three-block collision by width; its products 16<20 immediately determine the order. More generally (a,a+3d,a+3d) and (a+d,a+d,a+4d) agree at the first two moments for all a,d>0, but the product increases by 4d^3 on the second triple.

## Unbounded separation with identical three cut ranks

The first symmetric width collision allowing different numbers of blocks is already width 6. For example (1,1,4) and (3,3) both have S=18. The second gives exactly one bit of block entropy, and the first gives less since 16^16>9^18 (equivalently 2^64>3^36). Widths 1 through 5 have no symmetric partition collision; generating integer partitions and keying by sum of squares verifies that and the first width-9 three-block collision.

Now build two larger honest square masks by taking all k-fold products of the respective widths as the new block sizes. Their common width is 6^k, their common output count is 18^k, and the block distributions are exactly the respective k-fold product laws. The three cut ranks still coincide for any common choice of inner size. Their spectral rates differ by k times the original nonzero gap, so they can differ by order log of matrix width. This is not a small isolated tie of cut ranks; it persists under a literal recursively registered gluing of the matrices.
