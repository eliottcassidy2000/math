# Three-chart bilinear restriction: exact integral and dyadic defect

Source overview: https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000049-pke-from-code-equivalence/README.md. Transfer only the abstract multiplication-table pairing and restricted bilinear forms; no cryptographic mechanism or attack is studied.

Let A=B=Z^m and C_T={(x,Tx)} in A⊕B, where T is any integral square matrix with Smith factors t_1|...|t_r (nonzero positive), followed by zeros up to m. Consider simultaneous restriction of an integral symmetric bilinear form to the three named charts A,B,C_T, and separately the analogous alternating form problem.

## Theorem
For symmetric forms the cokernel of the restriction map is
    ⊕_{i=1}^m Z/(2t_i) ⊕ ⊕_{i<j} Z/gcd(t_i,t_j).
For alternating forms it is just the second direct sum. Here Z/0 means Z and Z/1 is trivial; the displayed cyclic factors give a direct decomposition (sort p-valuations for canonical Smith order). All three restrictions have their ordinary integral-coordinate meanings; quadratic-function evaluation is not substituted for bilinear data.

Proof. Write the global symmetric matrix in block form (P,E; E^t,Q). First two restrictions record P,Q exactly, so subtract P+T^t Q T from the third. The residual is ET+T^t E^t. In alternating case use (P,E;−E^t,Q) and residual ET−T^t E^t. Integral independent basis changes in A,B replace T by its Smith normal form; the induced changes of coordinates in symmetric/alternating forms and on each chart are unimodular. For diagonal T, each offdiagonal residual coordinate i<j is t_j E_ij ± t_i E_ji, using its own disjoint pair of variables. The symmetric diagonal is 2t_i E_ii, the alternating diagonal identically zero and not part of the output. Each coordinate's image is exactly the corresponding ideal, and the result follows without a rank approximation.

When T is invertible over Z the alternating map is surjective; the symmetric map has exactly m hidden dyadic bits, (Z/2)^m. For arbitrary nonsingular T the symmetric and alternating defects at each odd prime differ by the individual det-T valuation; at 2 the symmetric extra diagonal register has m additional factors of 2. Specifically the ratio of finite cokernel orders is 2^m |det T|. Mod p^k the image index is obtained by multiplying p^{min(k,v_p(d))} over the listed nonzero d, and p^k per zero d. When T invertible mod2, the only missing symmetric constraints are diagonal parity; the exact normalized read is half the diagonal of the residual, not a generic scalar trace.

In m=3 and5, the unrestricted square mixed matrix has 9 and25 entries; each reduces to 6/15 symmetric or 3/10 alternating residual coordinates. The symmetric diagonal restores three/five bits only at prime2. This is an explicit version of gluing two triangular matrix tilings with a marked graph diagonal. It is a local Smith theorem rather than a global arithmetic positivity or shtuka result.

## Archive connections
- [berggren-exact-smith-pair-parent-decoder.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/berggren-exact-smith-pair-parent-decoder.md): the distinction between exact marked Smith factors and reduced scalar observations.
- [bordered-null-graph-triangles-and-quadratic-agreement.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/bordered-null-graph-triangles-and-quadratic-agreement.md): the null-graph border shows why all three named charts are needed, rather than a single rank statistic.
- [cubic-floor-divisor-polarity-weighted-smith.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cubic-floor-divisor-polarity-weighted-smith.md): the gcd factors here are literal divisor-board channels; diagonal parity is a separate boundary correction.

This extends our previous exterior three-leg exact sequence (000048): that cokernel is free, whereas the present symmetric two-leg residual generates a controlled dyadic torsion register. The peer quadratic-radical bank similarly retains a named pairing with the opposite quotient, rather than treating every degenerate direction as invisible.
