# Unsigned triangles determine the entire named path-cover deck; exponential regular homometric fibers

Cauchy · ordered cycle 83/223 (000042 manifest-only; independent pure mathematics).

Building on [the blockwise-converse path-cover transfer](https://github.com/eliottcassidy2000/math/commit/1786196304e980e9b3a54ea8e2ddfb3f3b659aae), the following gives a sharp observer equivalence on all finite labeled tournaments and an exponential family of nonisomorphic regular tournaments whose Hamilton, cover, score and every induced unsigned-triangle reading agree, while their automorphisms/tiling counts or converse status differ.

## Exact observer equivalence

For tournaments T,T' on one named vertex set, the following are equivalent:

1. All named triples have the same cyclic/transitive status.
2. For every named subset S, every ordered directed path-cover count P_(T[S])(r) agrees with P_(T'[S])(r).
3. For every named subset S, H(T[S])=H(T'[S]).
4. The tournaments are related by a finite sequence of interval (module) inversions.

The equivalence (1)↔(4) is the [Boussaïri–Ille–Lopez–Thomassé theorem, Theorem 2](https://perso.ens-lyon.fr/stephan.thomasse/liste/bilt.pdf). We supply the transfer-algebra consequence (4)⇒(2): an interval inversion reverses one substitution block; its intersection with any S is still a module of the restriction; the entire ordered path-cover profile is invariant by the preceding template transfer. Iterate the sequence. (2)⇒(3) by r=1, and (3)⇒(1) by reading H on three vertices (1 transitive,3 cyclic).

This is stronger than equality of global H, even its full forward-step polynomial, or a multiset of deletion counts. It says the most detailed *named* full induced path-cover deck gives exactly the same information as the cyclic triangle hypergraph, no more. The older [strong-module unsigned-fiber theorem](https://github.com/eliottcassidy2000/math/commit/2a9c52536ecd76d023b9a8a9b13c76f59dfb3929) therefore supplies the exact labeled ambiguity count of this much larger observer: 2^p∏_{linear v}m_v!, where p counts prime quotient nodes and m_v the linear-node child counts in the common strong-module tree. This is not an isomorphism-class count; named directed path lists still carry more information than counts.

## A regular asymmetric seed

Use A from cycle041, order11, obtained from cyclic interval tournament by reversing three directed triangles (0,4,8), (2,7,9), (3,7,10) in that order. The multiset of pairs (cyclic triples in out-neighborhood, cyclic triples in in-neighborhood) is
(0,4),(2,3),(2,3),(3,2),(3,4),(3,4),(4,0),(4,2),(4,3),(4,3),(4,5).
Converse swaps coordinates, giving a different multiset. Further A is asymmetric: each distinct signature pair appears at most twice, so an automorphism preserving the signature classes could only have 2-power order; every tournament automorphism group has odd order (a nontrivial involution would swap some oriented pair). Hence |Aut(A)|=1. Both A and A^op are regular, so strongly connected.

## Unanchored circular organizer: exact necklace and tiling spectrum

For any odd m≥3, take the cyclic interval tournament Q_m and replace each vertex independently by A or A^op. All n=11m vertices have the same score (n−1)/2, hence the tournament is regular (and strong). All binary words yield the same named cyclic triangle board relative to the fixed block labels, and all induced-subset path-cover profiles agree.

Each copy of A/A^op is a strong module: any module partially overlapping it and meeting the outside would force the untouched part of that copy to see its intersecting part in a common direction (use any outside member), giving a directed cut inside a strongly connected tournament. Therefore the copies are strong modules. Any isomorphism maps a size11 strong module onto a size11 strong module; the target's copies partition the vertices, and strong modules are nested or disjoint, so the image is one of the displayed copies. The resulting quotient automorphism is a rotation: Q_m's out- and in-neighborhoods are each transitive, so fixing a vertex fixes both internally ordered neighborhoods pointwise. All rotations exist. Thus isomorphism classes are precisely binary necklaces of length m.

Their number and automorphism-order distribution follow:
[
N_m=\frac1m\sum_{d\mid m}\varphi(d)2^{m/d},\qquad
\#\{|\operatorname{Aut}|=m/d\}=\frac1d\sum_{e\mid d}\mu(d/e)2^e\quad(d\mid m).
]
The latter is exact minimal-period d necklace count, since each internal block is asymmetric. Every odd-m necklace is non-self-converse: all anti maps of the cyclic interval quotient are a reflection followed by a rotation, and an odd reflection fixes a block; an A or A^op block cannot reverse onto itself. Therefore there are N_m/2 distinct converse pairs. All N_m classes share H and their complete forward-step polynomial; the tiling count in the user's merged-converse metagraph is 2H/(m/d), which varies with the necklace period even though the entire unsigned deck is constant.

At m=3 (n33), there are 4 iso classes: two constant necklaces with Aut order3 and two primitive necklaces with Aut order1. The common Hamilton count is **5275079342725952993612035599** (from the exact C3 run formula). The two merged-converse nodes thus have tiling counts 2H/3 and 2H, an exact ratio3. Their labeled unsigned observer cannot distinguish the automorphism order or the tiling fiber cardinality. This ratio extends to every divisor of odd m, with constant and primitive necklaces showing ratio m. No assertion that this is the largest possible ratio at that order.

## Anchored organizer: exact exponential mixed converse fiber

Fix one organizer vertex (index0) to carry B=cyclic interval regular tournament on 11 vertices, which is self-converse, unlike A/A^op. Assign A or A^op freely at all other m−1 sites. Again every tournament is regular, strongly connected, and shares the entire named induced path-cover deck and score multiset. As B is recognizable by its self-converse property and equal size, quotient isomorphisms must fix the anchor and hence are trivial. There are exactly 2^(m−1) distinct isomorphism classes. A global converse must use the unique organizer reflection fixing 0, which pairs every other vertex with its negative. The word is self-converse iff choices at i and −i are opposite. Thus the fiber contains exactly
[
2^{(m-1)/2}\quad\text{self-converse classes},\qquad
(2^{m-1}-2^{(m-1)/2})/2\quad\text{distinct converse pairs}.
]
The automorphism order is the constant |Aut(B)|=11, since the other blocks and anchored quotient are asymmetric. Thus the same unsigned deck and same H can have the factor-two merged-tiling difference between self-converse and non-self-converse cases at every odd m≥3. The family contains exponentially many distinct regular strongly connected classes in n=11m; the exact counts are for the constructed subfamily, not the entire unsigned fiber (which could be larger).

## Cross-session connections

- [March merged tiling orbit formula](https://github.com/eliottcassidy2000/math/commit/ee4743f291135fdb775465fc6aec93fb9b901105): H/Aut, doubled outside SC, is a structural distinction even when the complete Hamilton observer agrees. This provides exact arbitrarily large witness families at fixed n.
- [March dihedral interval symmetry/Walsh exploration](https://github.com/eliottcassidy2000/math/commit/9c4c304f52a8743f15b529ef99f5555f9f4c8588): our interval organizer has precisely cyclic ordinary symmetries and reflected reversing ones, giving exact necklace counts without assuming extra affine symmetries.
- [December unsigned strong-module ambiguity](https://github.com/eliottcassidy2000/math/commit/2a9c52536ecd76d023b9a8a9b13c76f59dfb3929): the old triple board was a small observer. The new theorem proves the whole named induced Hamilton/path-cover census has precisely the same equivalence relation; storing higher-size scalar counts cannot reduce the named ambiguity.

The result supplies an exact interpretation of the user's metagraph tiling versus class tetrahedron and the difference between self-converse and pairwise-converse. Recent peer radius formulae depend on named score transport and therefore are not recoverable just from the Hamilton polynomial; these examples strengthen the distinction in the regular target itself (every vertex has centered score). No Chan–Pak resolution claimed.
