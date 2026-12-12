# Exact distance enumerator of a doubly regular tournament's transposition shell

This follows the [Paley 27 rank-two census](https://github.com/eliottcassidy2000/math/commit/607e26697332f7923a69e74c43ba1e474e9d9e6d) and the [prime Paley classification](https://github.com/eliottcassidy2000/math/commit/e4620c3656b75a7699874f2535794c0af90da496). It is about two members of the shell, rather than about each member's distance to the center. In prime Paley order this prescription covers the entire rank-two shell; at general doubly regular order it covers the transposition part, which need not be the entire shell.

Let S be any doubly regular tournament on n=4l+3 vertices, n≥7. Its labeled transposition shell consists of S^(ab) obtained by interchanging labels a,b. Distances count unordered arcs whose signs disagree. Set K=binom(n,2), H=binom(n,3), G=n(n−1)(n+1)/24, A=K l(l+1)/2, B=K (2l)(2l+1)/2. The shell has K distinct members, and unordered pairs have this exact enumerator (add counts if distances coincide):

| Relabelings | Distance | Multiplicity |
|---|---:|---:|
| Swaps overlap, cyclic triple | (3n−9)/2 | 3G |
| Swaps overlap, transitive triple | (3n−1)/2 | 3(H−G) |
| Disjoint swaps, cross-block checkerboard | 2n−8 | A |
| Disjoint swaps, cross-block odd parity | 2n−2 | B |
| Other disjoint swaps | 2n | 3 binom(n,4)−A−B |

Thus the shell's minimum arc distance is (3n−9)/2, and any two distinct members have sign-matrix difference rank exactly four. Each is distance n and rank two from S. In particular the overlaps of swap labels and their orientation, rather than the center distance alone, govern shell errors. This is a Hamming statement about source arcs, not an assertion that every four-port transform preserves Hamming distance.

## Proof

For a fixed pair (a,b), record the two outgoing signs from a,b to each exterior vertex. The counts of ++ and −− are both l by double regularity, and the counts of +− and −+ are l and l+1 in some order by regularity. Thus the swapped pair changes its own arc and twice the (2l+1) mixed columns, for a total n.

If swaps share one label, their relative permutation is a 3-cycle on a triple. Each outside column costs two flips exactly when its three signs entering from the triple are mixed. Summing the mixed-column counts for the three constituent vertex pairs gives 3(2l+1), but this counts the triple's internal comparisons too. Those account for three if the triple is cyclic or one if transitive. Each mixed outside column contributes two to this sum. A 3-cycle flips zero internal arcs of a cyclic triple and two of a transitive triple, giving the first two rows. There are three unordered overlapping swap pairs per triple, and the number of cyclic triples is G = binom(n,3) − n binom((n−1)/2,2), by counting transitive triples at their unique source.

For disjoint swaps, the two original flip sets can intersect only in the 2×2 cross-block. An entry is in both sets iff it differs from its row partner and its column partner. A checkerboard gives four such entries. Odd parity gives one. Every other block gives zero. For a fixed first swap, two exterior columns form a checkerboard iff they belong to the two different mixed types, giving l(l+1) choices. The odd-parity blocks take one column of matched type and one of mixed type, giving (2l)(2l+1) choices. Divide by two because either swap could be distinguished. Total disjoint pairs are 3 binom(n,4).

A transposition is an orthogonal reflection, so its conjugation difference has rank ≤2 (the per-arc count is nonzero, hence rank two). Between two shell elements the rank is at most four and even. None of the listed arc distances equals n for admissible n≥7. A rank-two difference of doubly regular boards necessarily changes exactly n arcs by the cited skew-plane classification, excluding rank two. All listed distances are positive, excluding rank zero and proving distinctness. The minimum formula follows by comparing the cyclic-triple distance to the checkerboard distance (the difference is (n−7)/2); cyclic triples exist.

## Exact replay

Direct enumeration of unordered shell pairs with bit-packed changed-arc masks in prime Paley examples:
- n=7, 210 pairs: 6:63, 10:63, 12:63, 14:21
- n=11, 1485 pairs: 12:165, 14:165, 16:330, 20:550, 22:275
- n=19, 14535 pairs: 24:855, 28:2052, 30:1710, 36:6156, 38:3762
- n=23, 31878 pairs: 30:1518, 34:3795, 38:3795, 44:13915, 46:8855
- n=31, 107880 pairs: 42:3720, 46:9765, 54:13020, 60:48825, 62:32550
- n=43, 407253 pairs: 60:9933, 64:27090, 78:49665, 84:189630, 86:130935
- n=47, 583740 pairs: 66:12972, 70:35673, 86:71346, 92:273493, 94:190256
- n=59, 1462905 pairs: 84:25665, 88:71862, 110:179655, 116:694666, 118:491057

The run uses the following independent pseudocode; distance keys not given by the formula are rejected as well.

```
arcs = [(i,j) for i<j]
mask[a,b] = sum(2^k for k,(i,j) in enumerate(arcs)
                if quadratic_residue(j-i) != quadratic_residue(swap(j)-swap(i)))
histogram = histogram_of_popcounts(mask[a,b] XOR mask[c,d]
                                   for distinct unordered pairs of swaps)
assert histogram == formula_after_merging_equal_keys
```

The shell is a local labeled object; this does not characterize all rank-four differences or give global descent. In particular the extra rank-two Paley(27) triples can produce shell distances absent from this transposition-only enumerator.
