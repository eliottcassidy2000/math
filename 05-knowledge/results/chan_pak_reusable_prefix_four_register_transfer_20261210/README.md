# A reusable prefix repair with a physical two-count match

This combines the seminar's ordered two-passage seam, shared-apex quadratic interference, and [zero-loss flip budget](https://github.com/eliottcassidy2000/math/tree/40d0fad9aac1d62c2ea454a80ba62a6c637d169c/05-knowledge/results/chan_pak_domino_flip_sharp_budget_20261210). The result carries an exact continuation state and realizes a +2 pair at any marked core whose vertex deletion has count one. It does not place arbitrary absolute heights.

## The four core readings

Let C be a tournament with marked v and R=C−v. Keep H=h(C), b=h(R), J=number of paths of C starting at v, and K=b+A, where A counts ordered two-path covers of R whose first path is nonempty and ends at a vertex beating v. The second path may be empty. Take any fresh tournament P before C, with all P→C, and flip v's contacts to a subset S of P. Use the following readings from P:

- d=h(P), B=Σ_{L⊂P} h(P[L])h(P−L), with h(empty)=1.
- X counts ordered two-path covers of P whose second path starts in S.
- Y counts those whose first path ends in S.
- Q counts those satisfying both conditions.
- F and Z count full P paths ending and starting in S, respectively.

Retain the very same mark v. The new packet is

    H' = dH + KX − bQ − FJ,
    b' = db,
    K' = BK − bY,
    J' = bZ      (P nonempty).

**Derivation.** Originally the only paths that can be lost approach v directly from P; there are FJ. A gained path has a new outgoing arc v→S. It runs through two ascending sides in the block order, P₁,R₁,v,P₂,R₂; subscripts denote actual paths on disjoint vertices. When R₁ is nonempty, the choice is AX. When R₁ is empty, the last vertex of P₁, if any, must avoid S, giving b(X−Q). Both prove the first identity. After removing v, P precedes R, giving db. In the two-path K reader, when R₁ is nonempty every partition/path pair of P works; the contribution is BA. When R₁ is empty its first path may end outside S or be empty, leaving b(B−Y). Finally a path starting at v must run through all of P before R and begin its P run in S, giving bZ. This proof also shows that no extra continuation state is needed for repeating this *particular* move.

To ensure preservation of all original paths, either choose a core with J=0, or append an unselected sink to P. The sink makes F=0, keeps d,Y,Q,Z unchanged, and doubles B,X (it can lie on either side unless the first path must end in S). A separate unflipped singleton prepended to the core has transfer (H,b,2K,0), a neutral reset which does not move v.

For a transitive m-prefix and last position unflipped, numbering positions j from 1 gives X=Σ_{j∈S}2^(m−j), Y=Σ_{j∈S}2^(j−1), and Q=Σ_{i<j, i,j∈S}(2^(j−i−1)+1_{j=i+1}). Thus the gain is the binary address times K minus a measured quadratic correction bQ. Unlike the one-apex-only calculation, this packet supports an arbitrary physical core and another fresh prefix.

## Exactly two different heights with the same continuation

Use the five-vertex P with outgoing adjacency bit masks [6,12,24,17,3] on labels 0,…,4. Compare S={0,2} and S={0,1}. Before adding the sink, both have

    (d,B,X,Y,F,Z) = (15,120,42,42,6,6)

and Q is 8 and 10 respectively. Append the unselected sink. The two builds now share

    (b',K',J') = (15b,240K−42b,6b),

and have H'=15H+84K−8b versus 15H+84K−10b. For b=1 these differ by exactly +2; both keep all paths of the same ordinal source P→C. They need not be related by a single zero-loss flip. Starting from a single marked vertex gives physical counts 89 and 91 with identical continuation (15,198,6). The gap for a further application grows with b, so the construction does not promise a reusable literal +2 after the first application. It does preserve a genuine relative correction 2b for every incoming core.

## Forced finite targets missed by the earlier two-seam family

All masks are zero-indexed. In each core list v=0; lists encode outgoing adjacency masks. Each target is certified by the transfer and directly counted in the replay.

| Target | P masks; switched subset | Core C masks | Old → new |
| --- | --- | --- | --- |
| 41 | [0]; {0} | [48,25,59,49,32,2] | 9→41 |
| 55 | [0]; {0} | [16,25,59,49,32,3] | 9→55 |
| 67 | [6,12,8,1]; {0,2,3} | [0,5,1] | 5→67 |
| 77 | [2,0]; {0} | [52,25,58,49,32,2] | 23→77 |

For 67 the core is transitive with v as its sink, so J=0 and the genuinely nontransitive prefix keeps the old paths even with no sentinel. Its d=5, X=18, Q=10, and core (H,b,K,J)=(1,1,4,0), giving 5+72−10=67. This is a concrete source change beyond the transitive prefix bank, not an extrapolation of the finite table.
