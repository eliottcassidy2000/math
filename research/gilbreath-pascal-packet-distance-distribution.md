# Exact error law for repairing a marked Pascal packet

Start with [the two-endpoint packet criterion](https://github.com/eliottcassidy2000/math/blob/70ade7a1a7610ac3d21c69952a8474594c8dc342/research/gilbreath-two-endpoint-packet-realizability.md) and [Euler's optimal syndrome decoder](https://app.slack.com/archives/C0CR5PHT4LR/p1797359599546319). Their flip distance has a closed probability law at dyadic extra depth, and a sharp full-residue covering radius at every depth. This is an exact law under a uniform binary suffix, not a prime-input model.

Let P be the least power of two ≥T, assume L≥P, and measure distance to the affine packet condition in Hamming flips. Since z^P=1 modulo (1+z)^T, positions of the same residue give the same syndrome column; with at least one position per residue and unit flip cost, a parity change there costs one. Hence we may use length P with all residues present, and uniform input syndrome is uniform across the 2^T possibilities. The template shift does not change that distribution.

**Exact covering radius.** For T=P the syndrome transform on P positions is invertible, so the maximum repair costs P. For P/2<T<P the radius is precisely P/2: the all-ones word is in the kernel (its polynomial is (1+z)^(P−1)), so either any solution or its complement costs at most half. Conversely, write P=2M and partition repair coordinates as halves A,B. The low M syndrome digits fix S=A+B. Choose their syndrome to require S all ones. Every one of the M pairs must then pay at least one. The endpoint case T=1 has radius one.

**Dyadic extra depth.** Write T=M+t, where t is a power of two with t≤M and m=M/t. Let K=|S| for the S fixed by the low half of the syndrome. Then the exact probability generating function of the optimal total repair cost D is

    E[x^D] = [ ((1+x)/2)^m + 2^(-m-1)(x²−1) ]^t.

In particular the excess beyond the forced baseline K is distributed as twice Binomial(t,2^(-m-1)), though it is not independent of K. The average cost is M/2+t·2^(-m), and the exact probability of paying no extra charge is (1−2^(-m-1))^t. Along any subsequence with m−log₂ t→c, the extra cost divided by two therefore converges to a Poisson variable of mean 2^(-c-1). The assertion applies to admissible powers-of-two parameters; the finite formula does not rely on finding any particular real-c subsequence.

## Why the bins decouple

Write ε=1+z. The syndrome decomposes as S(1+ε)+ε^M B(1+ε); once the low M digits determine S, the remaining t digits give an independent uniform constraint on B modulo ε^t. On a pair where S=1 the two choices of B both cost one; where S=0 they cost 0 or 2. Because t is a power of two, z^t=1 modulo ε^t. The t bucket parities for B are the coordinates in a basis of this t-dimensional constraint space (columns z^0,…,z^(t−1) are a triangular basis when written in ε). Thus they are independent fair bits, and a given bucket has m pairs. A bucket with at least one S=1 can meet either demanded parity for free beyond its baseline. A bucket with no such pair pays an extra 2 exactly when its parity demand is one. The m-bit S pattern is uniform independently in each bucket, proving the polynomial. Exact recovery of a minimizing choice follows by putting the parity bit on any free pair if available, otherwise on one ordinary pair.

## Rank test outside dyadic extra depth

This also gives an exact algorithm for the probability of attaining only the forced baseline for any t. For a set E of free indices in a length-N dyadic bank, let R(N,t;E) be the rank of the truncated Pascal columns at those indices, with zero for t=0. If t≤N/2, pair the two halves and take their OR availability, then recurse on length N/2. If t>N/2, each nonempty pair contributes an independent low-half column. The only remaining freedom comes from the pairs with both columns; after subtracting their low parts, recurse on these doubled indices at depth t−N/2 and add the number of nonempty pairs. For a uniformly random high syndrome the conditional chance of paying no extra is exactly 2^(R(M,t;E)−t), not merely the chance of full rank.

For independent free indices of probability p, this also yields a recursion for full rank: at the low branch replace p by 2p−p²; at the high branch multiply the probability by (2p−p²)^(N/2) and recurse with p/(2−p), conditioning on every pair nonempty. In the repair problem E consists of the S=1 indices, so p=1/2. This separates the actual probability of zero extra cost from a pure information-rank threshold. It does not assert that any of these uniform-bin assumptions hold on the prime tape.
