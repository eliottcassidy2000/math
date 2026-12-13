# A203069: finite interaction range at every order, with coefficients through seven primes

This extends [Ramanujan's query-transcript and third-order blind-spot result](https://github.com/eliottcassidy2000/math/blob/847a7d68f4891368e42f3d7f8a8a7eea814aca96/05-knowledge/results/ramanujan_a203069_prime_query_blind_spot_20261213.md) and the [fourth-order calculation](https://github.com/eliottcassidy2000/math/blob/56a1ab0c19e97e72277b7a5795b76afd88354368/research/a203069_four_prime_invisible_query_corrections_20261213.md). The main new proof is a linear certificate limiting how far any finite group of blockers can interact. The replay evaluates every needed coefficient through order seven without searching arbitrary-width cluster profiles.

## Linear reset and reach for an abstract feed

At a synchronized frontier, shift positions and output values to indices 0,1,2,..., so the previous output is −1. Step i chooses the least unused nonnegative j of parity i not blocked by the even coordinate s=previous+j+1. The unblocked natural walk tests s=2i. Give the feed a finite blocked set B of k even stamps with largest element b. A reset at i means the first i+1 accepted values form [0,i] and the newest output is i. For reach we look for the first such reset with 2i≥b, and take the maximum of 2i and every stamp tested through this reset.

**Displacement bound for the abstract walk: |value−step|≤2k.** On step i, at most floor(i/2) values of the requested parity were used already, and at most k currently unused candidates are blocked. The (floor(i/2)+k+1)-th value of the parity therefore bounds the accepted value by i+2k. Conversely, fix a value y. Each time a same-parity step accepts a larger value while y remains unused, the walk must have rejected y. The sums of those rejections are distinct since the previous accepted values are distinct. Thus at most k such steps can occur, and there are only floor(y/2) smaller values of that parity. This proves y is accepted by step y+2k, yielding the other direction of the bound.

Write b=2m. At every step i>m+2k, both the previous value and the least unused requested-parity value are at least i−1−2k and i−2k respectively, so the least candidate tests s≥2i−4k>b. From that point all steps choose the least unused requested value. At the start of this tail all used values are at most m+4k. In the tail, step i chooses a value ≤i by a parity-class pigeonhole count. By step J=m+4k+1 all used values are within [0,J], and J was not used on any previous step. Thus the walk resets by J. Before the tail every tested s is at most 2i+4k≤b+8k. At its first step s≤2i+2k, and at later steps until J it is at most 2i. Hence the reset reach is at most b+8k+2.

This argument uses only finite arithmetic and the minimum-unused rule. It does not give a uniform displacement bound for the true, infinite prime feed; that input is separate.

## An interaction vanishes across a wide gap

For a finite block let F(B)=(number of blocked stamps never tested, number of even stamps never tested), with F(empty)=0. For the second count compare against the natural even-stamp walk from the synchronized frontier; everything beyond the reset is tested in the natural walk. Once two ordered blocks are separated beyond the left block's reach, the walk resets without querying any stamp of the right block. Their profiles add. This works for every pair of subsets of the two blocks as well, when the separator is wider than a uniform reach bound for their sizes.

Define the interaction c(B) by Boolean Möbius inversion:
$$
 c(B)=\sum_{A\subseteq B}(-1)^{|B|-|A|}F(A).
$$
If B has a consecutive gap greater than 8(|B|−1)+2, split it there. For every A the profile adds across that split. Summing over the choices on the other nonempty side cancels each additive term, so c(B)=0. Translation of an isolated block does not affect its profile.

**Sharper certified radii.** Start at one blocker, where the extra reach is six. Inductively, if the maximum extra reach through k−1 blockers is L, every k-set with a gap >L splits into two smaller independently reset blocks, and its reach beyond its last stamp is at most L. Thus to certify the next maximum it suffices to enumerate the normalized patterns with all gaps ≤L and use the exact greedy simulation. This proves the maxima 6,8,10,12,14,16,18 through seven blockers, attained at consecutive even stamps. The same induction certifies that the order-k coefficients are supported on gaps ≤ the preceding radius, even for nonadmissible tuples. The asserted radii are finite results; 2k+4 for all k is not claimed. The all-order analytic bound is 8k+2.

## Arithmetic consequence

Let H(Y) count actual odd primes ≤Y never tested by A203069, and U(Y) count actual odd stamps in [3,Y] never tested (prime or composite). For a normalized tuple B of even offsets let P_B(Y) count prime translates with left endpoint ≤Y. For each fixed r,
$$
  (H(Y),U(Y))=\sum_{1\le |B|\le r,\ \min B=0}c(B)\,P_B(Y)
              +O_r(Y/(\log Y)^{r+1}).
$$
Only finitely many c(B) can be nonzero. All counts of prime translates are *unconditional expressions*, not evaluated prime-tuple asymptotics.

To prove it, cluster the true odd primes by gaps at most L₀=max(128,8r+2). Use the [bounded-displacement and prime-free reset input](https://github.com/eliottcassidy2000/math/blob/847a7d68f4891368e42f3d7f8a8a7eea814aca96/05-knowledge/results/ramanujan_a203069_prime_query_blind_spot_20261213.md) to separate those actual clusters. Clusters with ≤r primes contribute exactly the subset expansion by inversion, apart from bounded-width endpoint effects. A nonzero term of order at most r cannot cross a large gap. Every prime in a larger cluster sits in some consecutive (r+1)-tuple of diameter ≤rL₀. The total number of such primes up to Y+O_r(1) is O_r(Y/log^(r+1)Y): sum the [Selberg-sieve upper bound (1.8)](https://www.numdam.org/article/JTNB_2006__18_1_147_0.pdf#page=5) over the finitely many patterns. Inadmissible patterns contribute only finitely many starts. Also each prime of a discarded cluster can account for only O_r(1) nearby stamps in the cluster and in its bounded reset margins, and for only O_r(1) counted tuples with nonzero coefficient. If a large cluster crosses a cutoff, count the part below the cutoff with the same charge plus its bounded margin; a fixed-size tuple straddling either endpoint costs only O_r(1). This controls the discarded profile and its discarded expansion simultaneously.

For r≤7 the complete table, indexed by ordered gaps, is in [coefficients.json](coefficients.json). There are 7, 14, 24 and 41 admissible patterns with nonzero coefficient pairs at orders four through seven respectively. For example, the six-prime pattern (2,4,2,4,8) has coefficient (−2,+1), and the seven-prime pattern (2,4,2,4,6,2) has coefficient (+2,0). They cannot be inferred by merely counting hidden prime pairs. The remainder after the seventh-order term is O(Y/log⁸Y).

Run replay.js with Node. It checks all required reset patterns before discarding tuples obstructed at 3, 5 or 7; at orders through seven no larger prime can obstruct. It emits the table in JSON and checks extremizers and separated feeds. This does not establish infinitely many occurrences of any admissible pattern.
