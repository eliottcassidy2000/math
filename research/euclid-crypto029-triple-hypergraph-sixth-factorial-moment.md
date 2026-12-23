# Complete 6-edge parity-incidence census and sixth factorial moment (rotation 55/223)
Inspiration [000029 README](https://github.com/anthropics/crypto-notes/tree/main/notes/000029-pke-from-noisy-3xor), abstract ternary incidence arithmetic only. This is random iid vector labels on a public complete 3-uniform hypergraph. No secret equations, noise filtering, decoding, or cryptographic construction.

Label n vertices independently uniformly F₂^d, p=2^-d. Let Z count triples whose sum is zero, M=C(n,3). For any fixed k distinct triples, probability all zero is p^rank of their incidence vectors. Every linear dependency uses an even number of distinct triples (odd weights); no relation of two. Prior peer [even quartet census](https://app.slack.com/archives/C0CR5PHT4LR/p1797996980428459) gives D=15 C(n,5)+75 C(n,6) four-edge dependencies.

## Exact six-edge circuits
Every even six-edge set (all vertex degrees even) is a CIRCUIT: no proper even quartet subset since its complement would be a forbidden two-edge relation. Let Q count them. Character filter with j marked labels, N_j=j C(n−j,2)+C(j,3) negative triples, gives
 Q=2^(-n) Σ_j C(n,j) [z^6](1−z)^N_j(1+z)^(M−N_j).
Six triples carry18 incidences, so support at most9 labels. Evaluate n≤9 and binomial inversion by exact support size:
 Q=15 C(n,5)+1110 C(n,6)+17395 C(n,7)+82320 C(n,8)+122220 C(n,9).
This formula holds all n, not just interpolated: polynomial basis comes from choosing support of ≤9 and counting configurations using every support vertex. The character formula is exact for each support cap. Verified independently by enumerating sets of 3 triples and pairing equal XOR sums with disjoint triple names (each six-circuit counted ten ways): [{"n":5,"c":15,"H":[0,0,0,0,0,15]},{"n":6,"c":1200,"H":[0,0,0,0,0,90,1110]},{"n":7,"c":25480,"H":[0,0,0,0,0,315,7770,17395]},{"n":8,"c":253400,"H":[0,0,0,0,0,840,31080,139160,82320]},{"n":9,"c":1584450,"H":[0,0,0,0,0,1890,93240,626220,740880,122220]}].

## Another six-site object: three concurrent quartet relations
A six-triple set with two independent dependencies cannot contain a sextet relation. Two distinct quartets overlap exactly2 (overlap3 gives forbidden pair); their XOR is the third quartet. No dimension3 kernel: seven nonzero words would each have weight≥4 (total≥28), yet six coordinates each occur at most four times (≤24). Thus exactly three quartet dependencies, and their complements are three disjoint pairs of triples with the same XOR.
For fixed difference of weight2r, r=1,2,3, number of unordered pairs realizing it is N_r= C(2r,r) C(n−2r,3−r)/2 (split changed sites and choose common sites). They are automatically disjoint in triple names. Hence exact number of rank-four six-sets
 J=Σ_(r=1)^3 C(n,2r) C(N_r,3),
with unique pairing for each six-set. Similarly D=Σ C(n,2r) C(N_r,2)/3. This distinguishes a six-circuit from three overlapping quartets; neither is a simple tetrahedron count.

## Exact factorial moments and sixth correction
For k≤3, E C(Z,k)=C(M,k)p^k. k4 adds D p³(1−p); k5 adds D(M−4)p⁴(1−p); independent k5 cannot have two quartets (overlap≥3). k6:
 E C(Z,6)=C(M,6)p^6 + [D C(M−4,2)+Q]p^5(1−p) + J p^4(1−p)(1−2p).
Proof: D C(M−4,2) counts quartet incidences; exactly one quartet occurs in that many minus3J sets. Q sets have only one sextet relation. J have rank4 instead of rank5; replacing triple counts gives correction p^4−3p^5+2p^6. Notably J vanishes in sixth factorial moment correction at p=1/2, despite nonzero combinatorial inventory.
For factorial cumulants (coefficients of log E(1+u)^Z, scaled by k!), at order6 subtract binomial baseline −120 M p^6; correction is 720[(10D+Q)p^5(1−p)+Jp^4(1−p)(1−2p)] by dividing expansion by (1+pu)^M, using log(1+δ)=δ through degree6 as δ starts at u4.
Exhaustive bit/vector labels verified n4..7,d1..2: [{"n":4,"d":1,"N":16,"D":"0","Q":"0","J":"0"},{"n":4,"d":2,"N":256,"D":"0","Q":"0","J":"0"},{"n":5,"d":1,"N":32,"D":"15","Q":"15","J":"15"},{"n":5,"d":2,"N":1024,"D":"15","Q":"15","J":"15"},{"n":6,"d":1,"N":64,"D":"165","Q":"1200","J":"720"},{"n":6,"d":2,"N":4096,"D":"165","Q":"1200","J":"720"},{"n":7,"d":1,"N":128,"D":"840","Q":"25480","J":"6300"},{"n":7,"d":2,"N":16384,"D":"840","Q":"25480","J":"6300"}]. n9 Q=1,584,450, of which 122,220 fully supported. n6 D=165,Q=1200,J=720; n7 D=840,Q=25480,J=6300. These are exact hypergraph probability counts, not statistics of primes or decoding claims.

Three roots:
[Fano flip geometry](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/fano-flip-optimum-recovers-lines-and-six-spheres.md): actual hypergraph marks rather than only total incidence.
[Even cumulant first divergence](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-coarse-binary-even-cumulant-first-divergence-clarification.md): different six-mark count, illustrates need to distinguish overlapping cores.
[Poisson cumulant grading](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/poisson-profile-cumulant-grading-and-lattice-control.md): correction order not universal after dropping secondary structure.
Peer even-quartet result is extended to all six distinct triple constraints with two distinct correction types, unrelated to actual prime adjacency.
