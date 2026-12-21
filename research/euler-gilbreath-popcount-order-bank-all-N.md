# Exact popcount law for omission parity order banks

The [finite popcount census](https://github.com/eliottcassidy2000/math/blob/23d7f6422fc5432788e58e8d20b3542133a97222/research/euler-gilbreath-parity-order-bank-popcount-census.md) and the [reflected-cut lower bound](https://github.com/eliottcassidy2000/math/blob/290f381d007d8f0a451ba1344677aec74d08fd3c/research/hadamard-gilbreath-pre-mersenne-order-optimum-reflected-cuts.md) extend to all N≥4. The minimum number of distinct positive omission orders for full relative interior parity is popcount(floor(N/2)), even allowing **all** coefficient reports at each chosen order. This proves the count, not the stronger observed claim classifying all inclusion-maximal individual order supports.

Write N as its binary set bits, ignoring the units bit. For each remaining set bit Q=2^j (Q≥2), put i_Q=N mod Q and choose order m_Q=i_Q+1. These are precisely twice the successive partial sums of set bits of floor(N/2), plus 1+(N mod 2).

## Upper bound by adjacent edges

Use the [fixed-order submask interval](https://github.com/eliottcassidy2000/math/blob/38ce9683739050ec95b4bccf6a541e846afaf4e4/research/hadamard-gilbreath-dyadic-order-bank-full-interior-parity.md): edge i appears if a submask of S=N−m lies between max(0,i−m+1,2i+2−N) and min(S,i,2i−m). For m=m_Q, S is congruent to Q−1 mod Q, so every integer 0..Q−1 is a submask. On the left half, 1≤i≤floor((N−1)/2), choose s=max(0,i−m+1,2i+2−N). This works for
```
ceil(m/2) ≤ i ≤ m+Q−2
```
within the left half: the last lower term is ≤0 except at the odd center, where it equals 1 and the upper endpoint is at least 1 (m<N−1 for N≥4). The other inequalities follow from i≥1 and i≤m+Q−2. For the smallest Q, m is 1 or 2 so the strip starts at 1. For consecutive selected bits Q<Q', the next residue is i_(Q')=i_Q+Q, so the previous strip ends at i_(Q')−1; the next begins at ceil((i_(Q')+1)/2)≤i_(Q'). For the largest Q, the strip reaches the center, since m+Q−2=N−1. Reflection gives all remaining edges.

## Disjoint lower-bound bands, including the base rows

For every selected Q except the first one take the cut with left edge i=i_Q. A matching-order edge at that cut requires m≤2i by the upper submask endpoint. If m≤i, S mod Q=i−m, so every submask with s≤i<Q is at most i−m, contradicting s≥i−m+1. Thus its order lies in [i+1,2i].

* Even N: take the XOR of the cut and its reflection. As in the reflected-cut lemma, if the crossing edge is absent the resulting functional is zero on every report, including the base. The handle for the first selected bit is the reflected pair at edge 1, using only orders at most 2. For N even these reflected cuts are never the same edge.
* Odd N: use the ordinary reflected suffix cut on indices z=N−i,...,N. Its base coefficient at z>m is binom(N−m,z) mod2, and at z≤m it vanishes as long as 2z>N+1, by the [transposed base formula](https://github.com/eliottcassidy2000/math/blob/8aad521c73d41dcfa7c3edf2b8d8f4dbe4b1e2ee/research/hadamard-gilbreath-mersenne-omission-order-optimum.md). For m≤i the base sum counts all submasks of i−m (use binomial symmetry and S mod Q=i−m), hence is odd only at m=i. For m>2i the base sum vanishes except possibly at the center, when z=(N+1)/2; that center can only be the last test, so its band may extend to N−1. The first test is i=1=i_Q, with allowed range [1,2] by the identical argument (if it is central there is only one test).

Each functional is nonzero on the full relative parity space. The next residue i' equals i+Q>2i; for even N the next cut after edge 1 has residue at least 2 and its range starts at 3. Hence the bands are disjoint, and one distinct omission order is needed per selected binary bit.

The full basis still requires N−2 independent reports. This result optimizes the number of *orders*, not that rank, and does not recover integer overflow.
