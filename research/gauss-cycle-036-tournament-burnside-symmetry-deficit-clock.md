# A000568 by symmetry-deficit layers: the full asymptotic clock and the rooted perspective break

Cycle 51/223, 000036 (source protocol excluded; manifest title only). Return to the original tournament metagraph and the small-n perspective mismatch.

Let T_n be the number of unlabeled tournaments, P_n the vertex-rooted number, and N=binom(n,2). Burnside sums only odd-cycle permutations, since an even cycle contains a pair reversed by a power. For a permutation with nontrivial cycle lengths 2a_i+1 (a_i≥1), put r=Σa_i, m=number of nontrivial cycles, k=2r+m=number of moved vertices, and G=Σ_(i<j)(gcd(2a_i+1,2a_j+1)−1).

## Exact layer law
The loss D in number of freely oriented edge orbits relative to N is exactly
                 D=2rn−2r²−2r−G.
Indeed interactions with n−k fixed vertices lose 2r(n−k), and internal pairs lose binom(k,2)−r−Σ gcd (within each odd cycle a_i orbit types; between cycles gcd types). Expand k=2r+m to obtain the formula.

Consequently
n! T_n / 2^N = Σ_(r≥0) 2^(−2rn+2r²+2r) L_r(n),
where L_r(n) is the polynomial in falling factorials
Σ_(a partition of r) (n)_(2r+m) 2^G / [Π_j (2j+1)^(multiplicity j) (multiplicity j)!].
A falling factorial vanishes if k>n, and r=0 contributes one. Thus n controls the scaling, while a partition of r alone determines the full internal symmetry shape. No labeled tournament enumeration is needed.

For every r, gcd(2a_i+1,2a_j+1)−1≤2min(a_i,a_j)≤a_i+a_j, so G≤(m−1)r≤r(r−1). Equality for r≥2 occurs only for r disjoint 3-cycles (r=1 trivial). The degree of L_r is 3r and its leading coefficient is 2^(r(r−1))/(3^r r!). This explains why the first layer is the triangle, and the second is dominated by disjoint triangle pairs rather than a 5-cycle.

The first three terms beyond one are
(n)_3/3 · 2^(−2n+4)
+ (n)_6/18 · 2^(−4n+14)
+ (n)_5/5 · 2^(−4n+12).
The r=3 layer comprises 3+3+3, 5+3, 7, with losses 6n−30,6n−24,6n−24 respectively.

For any fixed integer R≥1, dropping all layers r≥R incurs O_R(n^(3R) 2^(−2Rn+3R²+R)). Proof: D≥2rn−3r²−r. At most (3r+1)n^(3r) permutations have support≤3r, for each layer. For r from R to n/6 successive bounds have ratio at most O(n³2^(−n+4)); for r≥n/6 the concave deficiency lower bound is n²/4−O(n) throughout r≤n/2, and the number of all permutations ≤n!. This supplies an all-orders asymptotic expansion with exponentially separated scales, rather than an informal assertion that nearly all automorphisms vanish.

## Rooted perspectives and the first failed coincidence
For P_n the same Burnside layer weight is multiplied by n−k, since the root must be fixed. Thus nT_n−P_n has the same layers but weighted by k. Normalized by n!/2^N its leading term is (n)_3 2^(−2n+4), and the next two terms are (n)_6/3 · 2^(−4n+14) and (n)_5 · 2^(−4n+12).
Undo normalization: the first layer is 2^(N−2n+4)/(n−3)!, the two r=2 terms are 2^(N−4n+14)/(3(n−6)!) and 2^(N−4n+12)/(n−5)!. For n=7 these equal 256/3, 128/3, and 16; the r=3 7-cycle contributes 8, giving total 152 = 7·456−3040. Individual Burnside terms need not be integers. This explains structurally why an initial central-binomial fit cannot persist. The 5-cycle and double-triangle corrections are distinct orbit types.

## The actual dominant symmetry type
For a uniformly random labeled tournament, the sum over r≥2 of fixed-permutation probabilities is O(n^6 2^(−4n+14)); if all nonidentity automorphisms have r=1, each is a single 3-cycle. Two distinct such cyclic subgroups either have disjoint supports (product of type 3+3), meet at one vertex (product a 5-cycle), or meet at two (choosing orientations yields a double transposition, impossible). Thus outside the r≥2 exceptional event the only possible nontrivial automorphism group is exactly C3, supported on a directed triangle module (external vertices must see all three identically). Expected number of fixed single 3-cycles is (n)_3/3·2^(−2n+4). To estimate union directly use triangle-subgroup events: distinct-support intersections imply a higher-layer permutation; alternatively each pair has intersection probability at most 2^(−4n+14), and there are O(n^6) pairs. Hence Pr(nontrivial Aut) ~ (n)_3/6·2^(−2n+4), and conditional on nontrivial Aut the group is C3 with probability tending to one. This is an actual generic symmetry carrier.

## Archive roots
- [March rooted perspective sequence](https://github.com/eliottcassidy2000/math/commit/a1e827f618dd6850052af16d097fe3044eed9bb3).
- [Dark/light Burnside distinction](https://github.com/eliottcassidy2000/math/commit/fb4ce005ca046901af7173092874996c51073b9f).
- [March anti-automorphism merged Burnside framework](https://github.com/eliottcassidy2000/math/commit/b67453a68541666c28f95f8f9d297c67a23d3738).
- Peer odd switch-class stabilizer classification gives a separate quotient; here the physical tournament, not switching class, is counted.