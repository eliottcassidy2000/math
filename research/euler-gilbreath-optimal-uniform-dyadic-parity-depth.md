# The optimal-budget dyadic parity bank stops exactly one row earlier

Extend [Hadamard's dyadic address bank](https://github.com/eliottcassidy2000/math/blob/c64c8627208edc2d63227584abad0aafa8cf9ff6/research/hadamard-gilbreath-optimal-dyadic-phase-address-bank.md). In the same cyclic phase model, retain all h=2^m base reads, m≥2, and allow exactly m later-row parity probes. The least possible maximum relative depth is **h−3**. The construction uses only cells that fit in a base lane of length h; the lower bound even permits cyclic shifts. If larger actual-prime fibers are not available, this is a conditional statement about the measurement model, not their realization.

## Construction

For each j=1,...,m−1 keep the position-zero probe at depth h−1−2^j. By Lucas this gives the indicator that index bit j is zero. Add the position-one probe at depth h−3; its support is a unit shift of the position-zero bit-1 probe. The joint values of the two bit-1 probes recover bit 0 as their XOR: the membership strings are 1100 and 0110 repeated (zero-based indices). Their difference alternates. The m probes therefore give all h distinct addresses, so a two-site difference changes some probe and all larger even differences already have weight at least four in the base reads. The reported binary code has distance at least three. The deepest probe is at h−3, positions zero and one both fitting inside the base lane.

## Depth obstruction

At optimal budget m, all h phase signatures must be distinct, hence exhaust the m-bit cube. Every probe consequently has support size h/2. For depth at most h−4 the possible supports of that size are exactly the translates of the bit-j-zero support with j≥2: Lucas gives support size 2^popcount(s), and an m-bit depth with m−1 ones is h−1−2^j. (At h=4 there is no such j.) A shifted bit-j support has period 2^(j+1) and h/2^j transitions around the cyclic order.

For each k=0,...,m−1, consider the h/2^k phases mutually congruent modulo 2^k. Probes of period at most 2^k are constant on this set. Distinguishing it therefore needs at least m−k probes with j≥k. In descending order their frequencies satisfy j_i≥m−i for i=1,...,m. If every j_i≥2 then the **total number of transitions**, with multiplicity across probes, is at most

    h [sum_(j=2)^(m−1) 2^(-j) + 2·2^(-2)] = h−2   (m≥3).

For m=2 no allowed probe exists. At least h transitions are necessary: each of the h adjacent phase pairs must have distinct signatures. This contradiction proves the depth bound. At h=8 this recovers relative depth five; at h=16 it gives relative depth thirteen. It does not rule out trading additional probes for reduced depth or dropping base reads entirely.
