# A bounded-alphabet Walsh rank bound for two-sided cube height

This refines [Weil's unrestricted Walsh obstruction](https://github.com/eliottcassidy2000/absolute-shtuka/blob/cb442870066d75981445d897c4f50bef74d9a091/research/weil-full-cube-height-walsh-rank-lower-bound.md) in the two-signed-binary-bank construction used by [Littlewood's optimal rank-five certificate](https://github.com/eliottcassidy2000/absolute-shtuka/blob/71f0c6e113821f826ed1bad727adfe2f7a8f25dd/research/littlewood-full-cube-rank-five-exact-height-two.md).

**Bound.** Suppose any rank-k factorization M=BA has an entry alphabet {−1,0,1} in just one bank and, modulo two, its two full palettes enumerate all nonzero k-bit labels. If H is the max-entry norm of M, then
```
2^k ≤ Σ_(j even, 0≤j≤2H) [t^j](1+t+t²)^k.
```
In particular with one signed-binary bank height two fails already at **rank nine** (460<512); height three fails already at rank fifteen (31,621<32,768). This does not rule out unrestricted integer factors in those cases.

Append the zero row and column, so the entrywise parity sign matrix is a Walsh matrix of rank 2^k. Use the even interpolation polynomial on the integers from −H to H, as in Weil. On the bounded factor, each exponent e>0 can be replaced by 1 for odd e and 2 for even e, by x³=x for x in {−1,0,1}. This preserves the parity of the total exponent and never increases the degree. All columns therefore lie in the span of the evaluation vectors indexed by the indicated exponent count. If only s of the k factor coordinates are signed-binary, replace the generating polynomial by (1+t+t²)^s/(1−t)^(k−s). One way to use this without restricting the original factors is to find independent columns of M of height one, and make those columns coordinate functions in a real rank factorization.

For any 0<t<1 the coefficient sum is at most t^(−2H)(1+t+t²)^k. Optimizing gives
```
H/k ≥ sup_(0<t<1) log((1+t+t²)/2)/(2 log t)
    = 0.1521235578… .
```
This improves the asymptotic coefficient 0.1469076… in the signed-binary grammar. The maximizing t is equivalently characterized by the tangent relation for the tilted ternary-exponent generating function. The numerical display is not needed for any finite-rank conclusion.

The mechanism is distinct from adding Boolean monomials to repair named faces. Here a bounded alphabet identifies polynomial coordinates that would otherwise be available; the parity comparison still needs the full Walsh rank. This is a local two-sided height bound, not a global descent claim.
