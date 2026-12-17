# Common-start Gilbreath parity bands diagonalize at every depth

The [dyadic joint-run law](https://github.com/eliottcassidy2000/math/blob/7f79f7e101f92e69e63d0cc8308d8a83d455bda4/research/gilbreath-dyadic-parity-run-joint-lag-exact-law.md) and [two shifted dyadic bands](https://github.com/eliottcassidy2000/math/blob/352f1bf69e50ccab7b1fc1aa98d0f0c13145135e/research/ramanujan-gilbreath-two-dyadic-bands-exact-overlap-rank.md) use edge graphs. With a **common marked start**, arbitrary depths and arbitrary widths have an even simpler exact law: apply the finite Pascal transform inside each reported band and merge literal degree intervals.

Suppose a band at depth d has width L and reports parities b_0,…,b_(L−1). Attach to positions d+1+k, 0≤k<L, the bits
```
c_k = XOR_(0≤j≤k) [binom(k,j) mod 2] b_j.
```
Any collection of such bands on a common start is consistent iff these Pascal-marked bits agree at every shared position. The rank is the cardinality R of the union of the integer intervals [d+1,d+L]. For independent fair site bits, each compatible collection has probability 2^(−R), exactly. This gives the full dependency space for the marked starts, not just an upper bound on rank.

## Proof

Write f(X) for a finite linear observation of site bits q via the shift X: the polynomial X^j(1+X)^(d+1) reads the jth band cell (relative to the common marked start). Absolute difference is subtraction modulo two, and the half-gap row has already taken one difference of q. Put Y=1+X. The observations in a band are the basis (Y+1)^j Y^(d+1) for j<L. Changing from this basis to Y^(d+1+k) is Pascal triangular with diagonal 1: multiply Y^(d+1) by (1+X)^k and expand. This is exactly the displayed bit transform. Across all bands the remaining rows are literal monomials in Y, independent at distinct degrees because X↔Y is an invertible polynomial substitution. This proves all three claims.

## Constant runs

For a constant band with value ε, the transformed report is ε at d+1 and zero at every later position in the interval, because Σ binom(k,j)=2^k. Thus, after merging duplicate depths, a constant band may be odd only if its starting degree lies outside all earlier bands. With equal widths L and increasing depths, this is exactly the inequality d_i−d_(i−1)≥L at every deeper odd band, without any dyadic restriction. This necessity applies to actual prime residues; the rank and fair-bit probability are statements about arbitrary site bits. A common start is essential to this basis argument: separate starts introduce different powers of X and need not align their monomials.

This is a change of basis that retains the marked Pascal information, rather than assuming independent constant-run constraints between depths. It does not address nonbinary integer heights or prove a prime occurrence.