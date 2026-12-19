# The unrestricted seven-vertex prime lane and the defect tradeoff

[Riemann's odd-mirror census](https://github.com/eliottcassidy2000/math/blob/5e6ac7e8a4913297bc4b42fe85f87b1898c2570a/research/riemann-chan-pak-seven-vertex-odd-mirror-prime-residue-sweep.md) gives five full prime counts congruent to 7 mod 8. Dropping the mirror requirement at order seven adds **23, 47, and 103**, giving the complete list below. For each count, the defect column is the minimum number of backward arcs over **all** orders of **all** seven-vertex witnesses. The final column lists positions of arcs to reverse in the transitive zero-based order.

| Full count | Isomorphism classes | Labeled tournaments | Minimum defects at order 7 | One witness |
| --- | ---: | ---: | ---: | --- |
| 23 | 8 | 40,320 | 2 | (1,6), (2,6) |
| 31 | 6 | 30,240 | 3 | (0,6), (2,6), (4,6) |
| 47 | 2 | 10,080 | 2 | (0,6), (1,6) |
| 71 | 7 | 35,280 | 3 | (0,6), (1,4), (3,6) |
| 79 | 5 | 25,200 | 3 | (0,6), (1,4), (2,6) |
| 103 | 10 | 50,400 | 3 | (0,4), (0,6), (1,5) |
| 127 | 1 | 5,040 | 5 | (0,2), (0,5), (1,4), (2,6), (3,6) |
| 151 | 5 | 25,200 | 5 | (0,4), (0,5), (0,6), (1,6), (2,6) |

Direct enumeration through order six gives maximum counts 1,1,3,5,15,45, respectively. In particular 23 and 31 first occur at six vertices, while all six remaining primes in the table first occur at seven. On six vertices there are 2,880 labeled witnesses for 23 and 1,440 for 31. All seven-vertex classes in this prime lane are rigid.

The order-constrained minima are not the same as the global minima. For 79 the [shared-endpoint formula](https://github.com/eliottcassidy2000/math/blob/fcea4acce77dd85eec91f65e8ac1786cd0bd472d/research/hardy-chan-pak-two-defect-shared-endpoint-exact-spectrum.md) reaches 79 with two reversals by using eight vertices. For 127, [the common-tail construction](https://github.com/eliottcassidy2000/math/blob/caf8e59fe282c4d955cb61505a3b1c969b1d47ec/research/heraclitus-chan-pak-common-tail-binary-count-and-31.md) reaches three with nine vertices, but the unique seven-vertex witness needs five. The same note reduces 151 to four in a larger witness, versus five on seven vertices. By contrast 71 and 103 achieve their global minimum of three already at their minimum order by the two-defect exclusion.

## Complete enumeration without assuming a mirror

Enumerate all 2^15 labeled six-vertex tournaments. For each unmarked mask, mark its entire orbit under 6! relabelings and retain one representative (there are 56). Extend every representative by one vertex in all 2^6 ways. Every seven-vertex tournament appears up to isomorphism, by deleting any vertex and relabeling its remaining six-vertex induced tournament. For each new seven-mask, count Hamilton paths by subset-ending DP and traverse its entire 7! orbit; count distinct masks and record the least Hamming weight of the backward-arc mask in that orbit. Across all path counts these marked orbits cover exactly 2,097,152 masks, independently checking completeness. For the prime lane, primality and the residue were tested on the full integers. No limit is claimed beyond the two-defect obstruction and the explicitly larger constructions cited above.
