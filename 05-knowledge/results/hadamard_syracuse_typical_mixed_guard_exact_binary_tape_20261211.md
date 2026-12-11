# Low binary digits are exactly a stars-and-bars sidecar for Syracuse addresses

The [worst-case mixed guard](https://github.com/eliottcassidy2000/math/commit/239db2b9fdb05cb14151c19af2dcd57c53f488f1/05-knowledge/results/riemann_syracuse_reverse_carry_mixed_guard_through_22_20261211.md) uses a last-difference valuation. Here is a full sequential decoding of the same low bits, with an exact dense *typical* mixed guard threshold.

An address with its d delay positions a_1<=...<=a_d in 0,...,k−1 has scaled integer

    Z = sum_(i=1)^d 2^(d−i+k−1−a_i) 3^a_i.

Read the delay occupancy tape from the last site toward the first. Write a 1 for a delay at the current site and a 0 for passing left across a site boundary. The full tape has d ones and k−1 zeros. The first b low bits of Z determine exactly the first b tape symbols, for b<=d+k−1 (and conversely).

**Proof.** After stripping the known terms and rescaling, at current site j with remaining delay indices 1 through d', the integer residual is

    R = sum_(i=1)^d' 2^(d'−i+j−a_i) 3^a_i.

If the last remaining delay is at j, R is odd, because its last term is 3^j and every earlier term is even. Output 1 and replace R by (R−3^j)/2. If there is no delay at j, R is even; output 0, divide R by 2, and decrement j. Every step consumes one binary digit. If all delays or sites except one are exhausted the remaining tape symbols are forced, so the same recursion and equivalence still hold. Running backwards from an unspecified integer residual shows that no information about the omitted tape suffix is carried by those b bits.

After m ones and z zeros have been read, the surviving input is uniform among weak compositions of d'=d−m delays in k'=k−z sites when the original was uniform. Indeed all extensions of the revealed tape prefix are equiprobable. The residual ternary modulus remains unchanged because subtracting known integers and dividing by powers of 2 is invertible there. Thus the residual has g+z effective ternary guard digits if the original modulus is 3^(k+g).

**Sharp dense rate.** Assume d/k->1, b/k->B<2, g/k->G>=0. For B log 2+G log 3 strictly above log(4/3), every history is recoverable for sufficiently large k. In fact the residual integer is nonnegative and <2^(d'+k'−1)=2^(d+k−1−b) regardless of the prefix. This follows termwise by bounding 3^a_i/2^a_i by (3/2)^(k'−1). Since the ternary modulus is larger, read the integer exactly and reverse the rest of the tape.

Conversely, if B log 2+G log 3<log(4/3), the success probability of *every* decoder tends to zero. The uniform tape has proportion of ones tending to 1/2; its prefix counts are hypergeometric, so d'/k->1−B/2 and k'/k->1−B/2 in probability. The conditional number of remaining histories is binom(d'+k'−1,d'), with logarithm (2−B)k log 2+o_P(k) by Stirling. At most 3^(k+g) of these can be decoded correctly under any rule. The strict-rate gap forces conditional success to zero with high probability, and averaging proves the claim. In particular binary and ternary guards exchange at their information rates, despite being views of the same exact address, not independent random data.

The direct proof even gives a universal sufficient inequality at arbitrary density: b log 2+(k+g)log 3 >= (d+k−1)log 2. For other densities the entropy converse need not match; the equality at density one is the same geometric maximum-entropy identity seen in the pure-ternary case.
