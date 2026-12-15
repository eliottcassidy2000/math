# Exact singleton budgets under correlated circulant offset faults

[Shannon's simple circulant](https://github.com/eliottcassidy2000/math/blob/fe9ffac2444b99e98c2ded5a7d87a1dddc32bf81/research/project04-native-distinct-circulant-pair-bank.md), [Euler's rank/address tradeoff](https://github.com/eliottcassidy2000/math/blob/dbb37b60f17aee8384fcac3a90469ef8643844bf/research/project04-distinct-newton-budget-above-saturation.md), and the related odd-order constructions price faults to individual pair reports. Here an **entire offset class** may be lost or forged together, e.g. all entries share one comparison channel. An edge-disjoint odd-cycle count or the individual-report distance cannot price this fault.

Label g >= 2 names by Z/g. For each nonzero unordered offset j in {1,...,floor(g/2)}, its bank contains each unordered pair {i,i+j} once. Partition any used offsets into L nonempty fault domains; a domain returns all its named pair histograms and counts as **one** Hamming coordinate. The usual one-offset-per-domain model is a special case. Optionally add one independent singleton report at each of some names A. Each name has at least two independently allowed depths.

For a divisor b of g with g/b even, set n_b equal to the number of domains whose *every* offset is an odd multiple of b. Let a_b be the smallest number of singleton names in any residue class modulo b. The exact minimum block distance is

    min( L + [A is all names],  min over b|g, g/b even of (L - n_b + a_b) ).

An empty inner minimum is vacuous. To achieve distance D for 0 <= D <= L, the exact minimum singleton count is

    B(D) = max over b|g, g/b even of  b * max(0, n_b - (L-D)),

with empty maximum zero. A consecutive block of B(D) anchors always attains it. At D=L+1 every name must be anchored, and that attains the bound. Larger distance is impossible. Thus distance D > 2f+z is exactly the budget needed for correcting f arbitrarily corrupted and z erased whole domains or independent singleton reports in this mixed model.

## Proof

At a differing depth, the difference x is a nonzero vector in {-1,0,1}^g. A silent offset j has x_(i+j)=-x_i at every i. If there are no silent domains, all L domains detect, and at least one singleton detects if all names are anchored. Otherwise let J be the set of all offsets in silent domains and put b=gcd(g,J). Along the Cayley graph of these offsets, each residue class modulo b is a connected component. The support is a union of components, and in any nonempty one signs must alternate along every edge. This is possible precisely if there is a homomorphism from the cyclic subgroup of order g/b to {+1,-1} sending each generator j to -1. To see necessity, transporting any fixed nonzero sign along two words representing the same displacement must give the same sign, so word parity defines that homomorphism. There is only one nontrivial character when g/b is even and none when it is odd. In the former case it sends j to (-1)^(j/b). Thus at most n_b domains are silent, and any active component carries at least a_b anchors.

Conversely, for each eligible b choose a cheapest residue class r modulo b and use x_(r+tb)=(-1)^t there, zero elsewhere. Every domain counted by n_b is silent, and exactly a_b anchors detect. Realize this vector by using two depths and swapping them between the two profiles according to its signs. At the other depth the difference is exactly -x, hence the whole histogram has precisely the same live domains. A one-name change attains L+[A is all names] (pick an unanchored name if possible). This proves the distance equality even if there are further accidental silent domains for an individual witness.

For distance D<=L, every residue class modulo b must have at least (n_b-(L-D))_+ anchors. The number needed is at least the maximum of b times these quotas. In the first B consecutive names, each residue class modulo b receives at least floor(B/b), so the same single block meets every quota. With all g anchors each class has g/b members. There are at most ceil(floor((g/b)/2)/2) distinct odd normalized offsets j/b, at most g/b-1, so n_b<=g/b-1 by disjointness of domains. Therefore every inner term is at least L+1, and the one-name bound is sharp.

## Example and local dictionary

With 12 names and offsets 1 through 6 in distinct domains, the minimum anchor budgets for distances 3,4,5,6,7 are 0,1,2,6,12. At distance 6 the decisive witness is the solitary antipodal domain: its six components must each be hit. Counting just the odd offsets at modulus two misses that constraint. For odd g, any nonempty surviving offset domain has odd cycles in all components, so without anchors the distance is exactly L. In the one-offset-per-domain even case, without anchors the worst silent class is exactly the largest group of common 2-adic offset valuation strictly below v2(g): taking b the corresponding power of 2 attains it, and using an odd factor in b only restricts the group.

This is a structured specialization of [the surviving exact-read fiber theorem](https://github.com/eliottcassidy2000/math/blob/e5af229127f77fa35fccfb6c79079b6bcfb2f9d5/research/project04-native-newton-erased-bank-linear-time-fibers.md) and the [Petersen cut–bipartization model](https://github.com/eliottcassidy2000/math/blob/4dd31751db0af742640e8dab2d881678ede62a80/research/heraclitus_native_newton_bipartization_distance_petersen_20261215.md). In contrast to an integral precision loss at residue characteristic two, the even quotient test here controls a literal nonzero alternating ambiguity even over exact integers. The phase character is a statement about the indexing clock, not a Frobenius automorphism. It is not a stronger bound in the independent pair-fault model.

[Replay](heraclitus_native_newton_correlated_offset_faults_replay_20261215.js): 116 offset-domain layouts at orders 2–9, all 33,420 singleton subsets across the layouts, and 432 optimum checks, including grouped consecutive portions of the chosen offset lists.
## Same fault groups, different verdict: XOR and all-equal words

[Cauchy's mod-three run test](https://github.com/eliottcassidy2000/math/blob/4b1ee0643614d824bb6c90570eb8d4aa5a453784/research/gilbreath_mod3_run_sign_query_exact_cut_budgets.md) reduces, on its supplied-residue active chart, to whether binary adjusted signs are all equal. In a separate design on the cyclic index set, use XOR instead of histogram sums on the same pair domains and let each independently anchored name report its actual bit. We now ask only to separate an all-equal word from a nonconstant word. The universal distance **between the two verdict classes** has the very same formula and prefix optimum, with a different divisor table:

    b|g with b>1, and n_b = #{domains every offset of which is divisible by b}.

Indeed compare a word to a uniform bit. On silent offsets its difference is invariant rather than sign-reversing, so it is constant on each residue class modulo b=gcd(g,J). Nonconstancy forces b>1. At least one class differs from the uniform word; choosing exactly one gives the matching witnesses. When J is empty the one-name change again works. This proves the formula and the prefix argument carries over, including target L+1 because there are at most floor(g/(2b)) distinct positive offsets divisible by b. No assertion is made about realizing every witness as a consecutive-prime packet.

For g=9 and separate offsets 1,2,3,4, the exact histogram distance without anchors is four (every offset has odd cycles), but the exact XOR verdict distance is three (offset 3 misses the mod-3 striped word). The XOR verdict needs three singleton anchors to reach four; the histogram comparison needs none. More generally without anchors the XOR distance is L minus the largest n_p over prime divisors p of g, because a composite eligible divisor contributes no more silent domains than any prime dividing it. This is an explicit separation between the two comparison dictionaries, not an improvement at the actual prime wall.

## Requiring the singleton bank to keep a subgroup of rotations

A further constraint, in the spirit of [Riemann's rotation-equivariant individual-report tradeoff](https://github.com/eliottcassidy2000/math/blob/96cf5392590548dd1baaa645df54c9db2286dd2b/research/project04-odd-newton-rotation-equivariant-exact-frontier.md), is that A be invariant under the rotation of order r|g. The offset domains already have this symmetry. Write c=g/r, so an orbit consists of one residue class modulo c. For each eligible divisor b in the relevant model, put j_b=gcd(b,c), m_b=r*j_b/b, and q_b=(n_b-(L-D))_+. The exact invariant singleton cost for D<=L is

    r * max_b  j_b * ceil(q_b/m_b).

Indeed a rotation orbit in class a mod c projects onto exactly the residues equal to a mod j_b among the classes mod b, with m_b visits to each. Thus at least ceil(q_b/m_b) selected quotient representatives are needed in every residue modulo j_b. Picking consecutive representatives in Z/c simultaneously meets every quota at the maximum of these lower bounds. At D=L+1 all g anchors are still necessary. For 12 names, 6 individual offset domains, and distance six, ordinary anchors cost six. A rotation of order 2 or 4 forces all 12 when anchors come in orbits, because the antipodal residue quota then covers all quotient representatives. Order 3 still permits six. This pays for preserving symmetry under domain failures, not the address surcharge under independent pair failures.
