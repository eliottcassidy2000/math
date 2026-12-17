# An exact two-coset obstruction for dyadic Lonely Runner shifts

Let N=2^h and q=2^e with 1≤e≤h−2, and put d=N/q. Work at distance 1/N on the N shifts of an anchor time where all speeds divisible by N are already safe. Suppose there are q odd moving speeds, two speeds of each valuation e,e+1,…,h−2, and no other unanchored speeds. Extend [Euler's all-depth antipodal obstruction](https://github.com/eliottcassidy2000/math/blob/1fb5f5d00a363ecf1fbc6ddbce8bf7d6173aceac/research/lonely-runner-dyadic-antipodal-two-edge-obstruction-all-depths.md) and [four-type signed-cycle test](https://github.com/eliottcassidy2000/math/blob/fa553de056c3b039f21b0e34c2de595833b5924d/research/lonely-runner-dyadic-four-odd-types-signed-cycle-obstruction.md) by retaining the **whole valuation-e coset**, not only its antipodes.

For each odd speed v, its inverse-distance type is the unordered sign pair {v^(-1),−v^(-1)} mod N. Then an abstract saturated cover with these types and independently movable phases is possible **if and only if** there is an odd residue δ mod d such that

1. every inverse type has an orientation s_i≡δ mod d; and
2. ∑s_i≡qδ mod N.

If either test fails for all δ, at least one shift is lonely in the actual speed profile, for any nonanchor phases. This result does not imply that actual phases realize every abstract cover that passes the test.

## Proof

A nonunit speed of valuation j contributes at most one full residue class modulo N/2^j to the conjugate bad-shift set: neighboring values in its reduced shift cycle are at least 2/N apart, and the bad interval is open and has length 2/N. Thus its bad set has size at most 2^j and is invariant under translation by d for j≥e. An odd speed contributes at most two shifts; if there are exactly two, their difference is the inverse type. The total capacity is

    2q + 2 Σ_(j=e)^(h−2) 2^j = N.

A cover must attain every capacity and be a disjoint packing. After the nonunit guards, the q odd edges must match two whole size-q cosets modulo d. They must be opposite parity, since every odd edge changes parity and a coset has one parity. Write them a+d·Z/q and b+d·Z/q with b−a≡δ mod d. Orient all the edges from the first coset to the second. This forces the orientation of each inverse type uniquely because d≥4. The displacements in coset coordinates are k_i=(s_i−(b−a))/d mod q. A bijection of cosets has total displacement 0 mod q, giving the second condition. Conversely, [Marshall Hall's prescribed-differences theorem](https://doi.org/10.1090/S0002-9939-1952-0050579-7) realizes every zero-sum displacement multiset of length q in Z/q as the differences of a permutation and the identity.

There is no extra abstract obstruction from the nonunit tiers: choose any two opposite-parity residual cosets. In each parity shore, follow its chosen path in the binary residue tree; the sibling at every level fills exactly one unused class of the prescribed size. Across the two shores this gives two cosets at each valuation. Their prescribed individual phases and those of the matched odd edges can be chosen independently in the abstract model. Physical anchor times for given speeds do not have that freedom; necessity is what transfers unconditionally.

## A sixteen-runner family missed by a free signed-sum check

At N=16, q=d=4, take types {1,3,5,7}. They pass the old unmarked signed relation 1+7=3+5. However, orientation toward δ=1 forces (1,−3,5,−7) and its sum is −4, not 4 mod 16. Reversing all signs cannot help. Hence no saturated cover is possible. Actual moving speeds are 1,7,11,13,4,12 followed by 16,32,…,144, with the sixteenth runner stationary. Anchor t=1/160 and shifts k/16; at k=3 the exact minimum distance is 1/10. The obstruction persists for nonanchor speed changes by multiples of 16 with the same anchors and distinct speeds. This is a family, not a solution of the sixteen-runner case.

## How many odd-type multisets pass?

There are d/4 unoriented odd classes modulo d. In a fixed class δ there are q possible oriented lifted types; use their multiplicities c_0,…,c_(q−1) on the q coset displacements. Feasibility is exactly Σc_i=q and Σi c_i=0 mod q. By the root-of-unity filter, the number of abstractly coverable odd-type multisets is

    (d/(4q)) Σ_(r|q) φ(r) binom(2q/r−1,q/r−1).

Indeed a filter character of order r gives generating function (1−x^r)^(-q/r), whose coefficient at x^q is the binomial displayed. The count is **10 of 35** at (N,q)=(16,4), **20 of 330** at (32,4), and **810 of 6435** at (32,8). A direct independent enumeration of permutations for each odd coset class gave counts 10,20,40,810,1620 at (16,4),(32,4),(64,4),(32,8),(64,8).

The useful archive comparison is [rainbow guard matching](https://github.com/eliottcassidy2000/math/blob/8e1b64fc4dff30b2752679356668ef367b7c83da/research/heraclitus-gilbreath-cap144-exact-optimal-prime-cutoff-223.md): a balance of labels alone loses the physical shores, while a shore-wise matching restores the allowed geometry. Here the coset reduces that exact geometry to Hall's cyclic displacement theorem. See [Allikvere's earlier finite frontier](https://arxiv.org/abs/2609.02604v2) for the distinct prime-gate method; the test here clears no general modular gate.
