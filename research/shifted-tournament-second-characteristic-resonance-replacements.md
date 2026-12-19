# The second characteristic resonance counts directed cycle replacements

Continue [the first shifted tournament resonance](https://github.com/eliottcassidy2000/math/blob/cd08e5fe06d7ca81432676feed3f7d2c580870cf/research/shifted-tournament-residue-characteristic-cycle-resonance.md). For a tournament T, let P_p(x) denote the shifted all-success polynomial at x=1/Q in odd characteristic p, and P_0(x) its stable integer-gain version. Let E count arcs, C_p count directed p-cycles, and R_p count unordered pairs of directed p-cycles differing by one replaced vertex: in one cycle replace a consecutive segment x->u->y with x->v->y, with v not already in that cycle, leaving every other arc unchanged. Then

    P_p(x)-P_0(x)
      = -C_p x^(p-1) + ((E-binomial(p,2)) C_p - R_p) x^p
        + O(x^(p+1)).

So the next correction does not just count cycles. After subtracting the isolated one-edge contributions it counts exactly how directed cycles share a replaceable vertex slot.

## Proof

Use the shifted forest law. A newly consistent set S of rank p contains a simple cycle whose nonzero signed winding is divisible by p. Its length is at most p+1. Because winding and length have the same parity, length p+1 cannot give a nonzero multiple of odd p. Thus S contains a directed p-cycle C. The p cycle labels in the consistency equations are the distinct phases 0,...,p-1 times the nonzero shift. A chord is impossible: phases of nonneighbors are not separated by ±1 modulo p. (At p=3 there are no chords.) Rank p permits exactly one additional vertex in C's component, or one disjoint edge. Either way adding only one edge outside the vertex set of C always works, with positive inclusion-exclusion sign because p+1 is even. There are E-binomial(p,2) such edges per C, and each resulting set has just one directed p-cycle.

In the remaining case one additional vertex v is attached to C by at least two edges. At any phase j for v, the only allowed incident neighbors on C are phases j-1 and j+1, and the arcs must pass through v in the same direction as C. This yields exactly two attachments and a second directed p-cycle, obtained by replacing C's phase-j vertex with v. Conversely any replacement pair yields such a set. The set has exactly two directed p-cycles, since v and the old phase-j vertex form the only alternative routes; no edge can connect them in this set. Such a set has sign (-1)^(p+2)=-1 and corresponds once to an unordered pair. Rank p excludes every other attachment. All stable-consistent sets were already p-consistent, so there are no subtractive classes beyond these signs.

On four vertices the strong tournament has two directed triangles and one replacement pair, so the second correction is 2·3−1=5; the one-cycle classes have correction 3. These agree with [the exact four-vertex shifted polynomials](https://github.com/eliottcassidy2000/math/blob/7d68470879e4b55c32157af0ac46eed2ef3d0325/research/shifted-residue-forest-law-directed-triangle.md). The same argument for p=5 measures replaceable pentagon slots. This is a finite gain-graph statement, not a descent or an open conjecture resolution.

## One spare vertex: the replacement graph is bipartite

The parallel [coefficient proof by Euler](https://github.com/eliottcassidy2000/math/blob/dfa904e1498ca52196646f41c44c66b199d34f61/research/euler-shifted-tournament-resonance-next-coefficient.md) independently reaches the same local count. When n=p+1 the correction polynomial has *no higher terms*, and its replacement term has extra structure. Join two directed p-cycles when they differ by one replacement. This graph is bipartite: list each cycle in forward order, followed by its omitted vertex, and use permutation parity relative to any fixed order of the p+1 vertices. Rotating the p entries preserves parity because p is odd. A replacement exchanges one entry with the omitted vertex, reversing parity.

Every degree is at most (p-1)/2. For the unique omitted vertex v, give each cycle vertex bit 1 if it points into v, and 0 otherwise. A replacement at index j requires (bit_(j-1),bit_(j+1))=(1,0). Advancing by 2 traverses the entire odd cycle; the number of 1-to-0 transitions on a cyclic binary word of odd length is at most (p-1)/2. In particular triangle replacements (p=3) form a matching; pentagon replacements (p=5) form disjoint paths, isolated vertices, and even cycles. Thus 0<=R_p<=(p-1)C_p/4 when only one spare vertex is available, and the exact polynomial difference on p+1 vertices is

    Q^p (P_0(1/Q)-P_p(1/Q)) = (Q-p)C_p + R_p.

The recurrence-free coefficient identity and the bipartite degree bound are separate: the former counts joint failures, the latter constrains how the named cycles may exchange a vertex. Direct signed-equation enumeration matched the two coefficients in 45 five-vertex characteristic-three tests and 14 six-vertex characteristic-five tests.
