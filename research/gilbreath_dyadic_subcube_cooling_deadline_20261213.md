# Exact subcube certificates for a cooling deadline

The [shared binary row test](https://github.com/eliottcassidy2000/abstract-structures/commit/5be0bb64d037d1b2a0b2014c97379158b00e4c8c) certifies terminal apices by counting sufficiently many post-hot ones before each prefix's own deadline. Different marked bits can certify those ones without identifying any individual nonzero driver. The link is the binary subset transform, with the **numerical tick order** retained. It is not an argument that a suitable binary row is reached at a uniformly bounded depth on primes.

## One certificate per batch of subcubes

Start at any binary difference row on the needed triangular cone. Reverse its entries up to the right endpoint in question and call them a_j (j=0 is rightmost). The next 2^k diagonal driver bits, indexed from zero, are

    f(v) = XOR_{j ⊆ v} a_j,                 0≤v<2^k,

where subsets refer to binary supports. This is Pascal parity and can also be read as a multilinear polynomial with coefficients a_j. Fix a k-bit mask S. For every complementary mask u disjoint from S, the XOR over the entire time subcube {u|v : v⊆S} is exactly XOR_{T⊆u} a_(S|T): every monomial failing to contain S cancels in pairs.

Let U be the first q complementary masks in **numerical order**. U is a downset under taking subsets. If a_S=1 and a_(S|T)=0 for the other T in U, each of those q distinct subcubes has odd weight. Thus at least q unit drivers arrive by tick S|max(U). No need to read the internal locations of the ones. The claim is sharp given just these q prescribed coefficient bits: f(v)=1_{S⊆v} puts each one at its last possible tick in its subcube. This can certify short time prefixes as well as entire dyadic blocks. In particular a maximal monomial S with no nonzero strict supersets gives at least 2^(k−|S|) hits across the block; the same coefficient view records **how early** they must occur. Choice of S affects the deadline, not just the count.

There is also a simple information lower bound: in the unrestricted binary-row model, no transcript of fewer than q linear one-bit probes can certify q or more drivers equal to one. The subset transform is invertible, so write the probes as linear equations in the driver bits f. Any consistent system of rank d has a solution of Hamming weight ≤d (use a column basis of the probe matrix to represent its right-hand side). The same argument follows the realised branch of an adaptive linear reader. Thus the q-read certificate hits the generic information bound; this is not a bound on the work to discover a helpful mask, nor a lower bound when one uses prime-gap arithmetic.

## The late finite case at 20,831,641

Use the actual [30-million-prime shared-row certificate](https://github.com/eliottcassidy2000/math/blob/42d7a0fecddb9bfb870aaac1ac65b1fd6fc48896/research/gilbreath_shared_binary_row_suffix_budgets_to_thirty_million_20261213.md). In the zero-based driver convention, the last hot driver is at 160 and the 83rd later one is at 331 (after the update this corresponds to row 332). Starting at tick 231, take k=5 and S=1. The 13 coefficient addresses 1,3,…,25 are (1,0,…,0), so the 13 consecutive tick-pairs have odd parity, guaranteeing 13 hits by tick 256. This certificate leaves their choices of odd/even member unobserved.

For a full audit, let each proposed disjoint time block start at s and have power-of-two length within [161,331]. Obtain its coefficients from the row at s along the same endpoint. For each mask S, scan complementary addresses in increasing order and stop just before the first nonzero a_(S|T) with T≠0 (if a_S=0, skip S). Store the largest certified q for the block. Taking a maximum-weight disjoint selection of blocks by interval DP certifies **all 83** necessary later ones in 25 blocks (three certifying 1 each, eleven certifying 2, seven certifying 4, two certifying 7, two certifying 8). This finite certificate agrees with the existing literal suffix count; it does not improve its endpoint nor prove a uniform prime bound.

For replay, list the consecutive primes backward from 20,831,641 as P_0,P_1,… using trial division. If p_i=(P_i−1)/2 mod 2, the coefficient at reversed address j on driver row s is XOR_{b⊆s+1} p_(1+j+b). This uses the previous prime as the right endpoint of the driver cone and the extra difference from prime residues to half-gaps. Trial division of just the needed backward primes suffices; the actual **binarity** at these rows is provided by the cited shared-row computation, not by that residue replay.

The 25 chosen blocks, encoded start/length/mask/hits, are:

```
161/1/0/1, 164/16/2/7, 181/2/0/2, 183/4/1/2, 187/8/3/2, 195/4/0/4, 199/4/1/2, 204/8/2/4, 213/16/8/8, 229/2/0/2, 232/1/0/1, 233/4/1/2, 237/16/1/8, 254/16/2/7, 271/4/1/2, 277/8/4/4, 285/2/0/2, 287/4/1/2, 291/2/0/2, 294/2/0/2, 297/8/4/4, 309/8/1/4, 322/4/0/4, 327/1/0/1, 328/4/0/4
```
