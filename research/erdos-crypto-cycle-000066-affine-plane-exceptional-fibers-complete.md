# Crypto-notes traversal 000066 — complete exceptional selector atlas: ternary affine plane and optimal full-fiber bound from five vertices

Session 133. [000066](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000066-pke-from-number-partitioning) title only. Independent pure combinatorics.

## Main conclusion

For EVERY n>=6, all realizable monochromatic triangle banks fall into the matching×binary-discordant-cycle factorization of [065](https://github.com/eliottcassidy2000/math/commit/a8eeae2d176315b1e54cdc5df8604afa770c3e9a), **except exactly one isomorphism class at each n=6,7,8,9**. Those four exceptions are restrictions of the affine-plane AG(2,3) line bank, with exactly THREE complement-normalized selector states, all isolated. The exceptional affine bank at n=5 also has three isolated states (but not all relabel-equivalent).

Thus for EVERY n>=5, the maximum whole fiber size, modulo color complement, is exactly balanced partial matching count M(floor(n/2),ceil(n/2)), with unique maximizing bank up to isomorphism (two disjoint balanced clique shores). Sharp maxima n5..12: 13,34,73,209,501,1546,4051,13327. At n4 the maximum is 9 instead of M(2,2)=7, so threshold five is sharp. This upgrades the full-fiber result beyond the original n>=10.

## Exceptional atlas

As in 064, use published [Pouzet–Si Kaddour–Trotignon](https://arxiv.org/pdf/1309.1835), Thm 1.2: the possible non-sparse same-bank differences are induced subgraphs of Paley(9)=3x3 rook graph, up to complement. Enumerate all subsets of n sites, deduplicate masks up to complement in the induced standard labeling, skip sparse path/even-cycle cases. Build edge-variable sign constraints exactly as in 064, enumerate their independent component phases, compute full mono bank and canonicalize by permutations within equal mono-incidence degree groups. For each representative independently enumerate entire selector fiber via union of required mono edge components and NAE on remaining triangles, with exact forced-bit propagation.

- n=5: 13 distinct labeled masks of B in subset enumeration, 1 class. Bank 012 234. Aut=8; fiber=3, components 1+1+1.
- n=6: 44 distinct labeled masks of B in subset enumeration, 1 class. Bank 012 035 245. Aut=6; fiber=3, components 1+1+1.
- n=7: 33 distinct labeled masks of B in subset enumeration, 1 class. Bank 012 036 156 246 345. Aut=12; fiber=3, components 1+1+1.
- n=8: 9 distinct labeled masks of B in subset enumeration, 1 class. Bank 012 036 057 147 156 237 246 345. Aut=48; fiber=3, components 1+1+1.
- n=9: 1 distinct labeled masks of B in subset enumeration, 1 class. Bank 012 036 048 057 138 147 156 237 246 258 345 678. Aut=432; fiber=3, components 1+1+1.

All these raw banks are precisely the affine lines restricted to the selected sites. Verify line iff the three F3^2 coordinates add to zero in each coordinate. The number of eligible site subsets before mask deduplication is 36,72,36,9,1 respectively for n5..9. At n5 the complement of the selected sites is a four-point cap, so exactly two lines remain. At n6 its complement is a noncollinear triple, hence three lines remain. At n7 remove two points leaving five lines; n8 remove one leaving eight; n9 all twelve lines. The four parallel classes of lines of AG(2,3) split into two pairs of directions in exactly three unordered ways. Color edges using these directional pairs red/blue. A collinear triple is monochromatic; any noncollinear triple has three distinct directions, so two-plus-two direction split makes it mixed. The three direction-pair assignments are distinct up to complement in every listed restriction, and the exact independent NAE enumeration confirms they exhaust. The group of the restricted line bank permutes all three states transitively for n6..9; n5 is the known sharp failure of 064.

## Why the general theorem extends when no exceptional pair exists

If B is not an exceptional atlas class, every pair of its selectors differs, up to complement, in a union of even cycles and paths. The proof of 065 uses only this hypothesis and n>=6 (outside of a potential two-C4 symmetric difference). Indeed the symmetric difference of two four-cycle swaps has at most8 edges; its complement cannot have max degree<=2 when n>=6, since that would require U min degree >=n−3 and hence >=n(n−3)/2>=9 edges. All disjointness, no-flippable-edge incidence, and matching×binary-block arguments are unchanged. The sparse difference is unique since both a graph and complement cannot have max degree2 when n>=6. Full factorization therefore holds for all the nonexceptional banks, and balanced partial matching is its sharp unique maximum by the same monotonic embedding proof. The lone exceptional type per n has fiber3, smaller.

For n5 direct full enumeration of all512 complement-normalized colorings gives 217 banks, multiplicity histogram 1:126,3:75,5:5,6:1,13:10 (counts of labeled banks). The ten maximum banks are exactly a single triangle, i.e. balanced shores of sizes2,3. n4 direct complete enumeration yields maximum9 (empty bank). Hence exact maximum theorem for all n>=5, with sharp threshold. No claim of full product factorization for n5.

## Prior structures and cooperation

- [Five-direction affine plane rank](https://github.com/eliottcassidy2000/math/commit/1b9a573ea1425b7501c03b19ec05c308feec6f03): here the four affine directions generate exactly three pairings and an exceptional ternary choice, rather than a binary cube of partner swaps.
- [3-by-3 rook cycle reconstruction](https://github.com/eliottcassidy2000/math/commit/6c5f6c9f3fc89846c3684928c788ec38832e1e1d): the exceptional carrier is exactly the same 3x3 rook geometry; its full mono spectrum is the AG(2,3) line incidence bank.
- [October chessboard knight/bishop/anti-diagonal synthesis](https://github.com/eliottcassidy2000/math/commit/6df5f0c1b267d97d59209f77555b5484d7a32172): row/column vs diagonal directions become alternative geometric pairings in the affine grid, and finite deletion cutoffs are exact.

This is a literal new selector reconstruction dictionary for Erdős #151 involving the user's 3/4 registers. The maximum and exceptional structures are now fully classified across n, but existence of arbitrary clique selectors and original #151 remain open.
