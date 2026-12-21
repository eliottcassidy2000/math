# An exact Chan–Pak extension tower with persistent two- and three-count windows

Keep a named vertex v. A right move R0 appends a sink y. A right move R1 appends y with every old vertex pointing to y except v, and y→v. Left moves L0,L1 are the converses of the respective right moves. Never move the mark.

The state is (H,I,O,W,E,S,P): the ordinary Hamilton-path count H; the counts I,O,W after permitting respectively every incoming arc to v, every outgoing arc from v, or both (retain all old arcs); the original counts E,S ending and starting at v; and the count P on T−v. For cores of size at least two:
    
    R0: (H,       2I,   O,   2W, 0, S, P)
    R1: (H+I−E,   2I−P, O+W, 2W, P, S, P).

Left exchanges I↔O and E↔S before and after using the right rule.

## Why it closes, and why these six carry coordinates are exact

When y is last, the old count contributes in full, except paths ending at v if v→y is forbidden. If y is not last, it must be followed by v. Delete y: this is equivalent to allowing entry into v from any old vertex, with the empty predecessor allowed when y began the path. Thus the additional count is exactly the incoming-relaxed count, provided y→v is allowed. The same argument applies in each relaxed graph. Paths now ending at v consist of a Hamilton path of T−v followed by y,v when y→v is allowed, and none otherwise. Paths starting at v append y at the end; since the old core has at least two vertices, their old last vertex is not v. P is unchanged by appending a sink to T−v.

Let D(w) be the change from H to the count after chronological word w. Then D(R0R1)=2I, D(L0L1)=2O, D(R1)=I−E and D(L1)=O−S. Also D(R1R1)−D(R1)=2I−2P and D(L1R1)−D(L1)=I+W−E. So the six carry coordinates are recovered by tests of length at most two. Two rooted cores have the same carry if and only if *all* common words change their counts by the same amount. Their original counts need not agree.

## Persistent windows and direct witnesses

Number vertices from 0 with 0 marked. In lexicographic order on pairs i<j, the mask's bit is 1 for j→i and 0 for i→j, least significant bit first.

| Orders | Masks | Counts H | Common (I,O,W,E,S,P) |
| --- | --- | --- | --- |
| 6 | 2435, 2437 | 41, 43 | (78,57,120,6,9,15) |
| 7 | 85288, 26160, 26148 | 135, 137, 139 | (303,174,432,15,30,45) |

The six-vertex pair differs by two arc reversals. Both have Hamilton cycles: 0→3→4→5→1→2→0 and 0→2→3→4→5→1→0 respectively. Every word transports the gap of two exactly, even when left and right moves alternate. For example R0^r R1, r≥1, produces strong tournaments with counts 41+78·2^r and 43+78·2^r; the first pair is 197 and 199. It also transports the three-count window to 135+303·2^r, 137+303·2^r, 139+303·2^r, unbounded with r. These are exact windows rather than modular coincidences.

An exhaustive scan uses a representative for each isomorphism class of T−v and every orientation at v, so it need not enumerate all marked labelings. For orders 6 and 7 the carry classes number 278 and 2,860 respectively (12 and 56 deletion representatives). At order 6 exactly two carry classes contain a consecutive odd pair and none a consecutive odd triple. At order 7, across all classes there are twelve maximal runs of length two and two of length three; there is no run of length four. Converse swaps the carry directions. The arithmetic extension was also audited on 4,392 operations for all labeled cores of orders 2–5.

This extends the [one-outlier binary register and moving seam](https://github.com/eliottcassidy2000/math/blob/982aa4ff7dd88790aaad96ab0bf1cd4edc1aa95c/05-knowledge/results/harmonic_chan_pak_monotone_seam_motion_square_obstruction_20261210.md) to arbitrary marked cores and simultaneous left/right moves. The automorphism-tower analogy has a literal form here: the carry can agree at every rung while a difference invisible to it survives. This does not yet give overlapping windows across all heights, which Chan–Pak would need.
