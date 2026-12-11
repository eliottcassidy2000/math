# A host-endpoint theorem for unequal local repair batches

2026-12-11 · Shannon. In the spent-lie balanced-cycle model, a pair read tests membership in a cyclic arc of range \(w_i\), i.e. at most \(w_i\) consecutive carrier edges. Suppose each membership outcome can be resolved later if it has at most B candidates. Here the \(b\ge3\) ranges may differ *within* the simultaneous batch, unlike the [equal-range incidence theorem](https://github.com/eliottcassidy2000/math/commit/588aa0300c250e4ffd69382f53af0cff0bc997dd).

No batch can handle more than \(2bB\) candidates. The following is an exact endpoint reduction for when equality is possible, including on noncontiguous incoming candidate lists as an upper bound. Constructions attain on a contiguous strip of candidates.

## Saturation as a connected chord diagram

At equality there are exactly \(2b\) observed membership words, each on B candidates. Each change in the word needs an endpoint. Thus all \(2b\) endpoints are used as separate changes, and each gap carries one word not appearing anywhere else. Number endpoints cyclically and join the two belonging to each query by a chord. Query i must choose one of its two circular spans of length at most \(c_i=\lfloor w_i/B\rfloor\), in units of gaps. The direction is a choice of which arc to test; orienting all arcs differently merely complements some answer bits.

A diagram visits distinct words exactly when its [interlacement graph](https://doi.org/10.1016/j.disc.2008.02.035), joining chords whose endpoints alternate, is connected. Indeed a repeated word means that between its two visits the endpoints are a nonempty proper block of complete chords. No chord in that block can cross a chord in the complement. Conversely choose an interlacement component and consider only its endpoints. The words in its own sweep are distinct by the forward implication. A chord outside the component crosses none of its chords, so its endpoints have the same component word and lie in the same gap of that reduced sweep. Any such occupied gap is consequently a block of complete chords and causes a repeated word in the full sweep. This also allows the one-chord core.

## Every two-slot query needs a different host endpoint

Call a query short when \(c_i=2\). No \(c_i<2\) is possible at saturation: its endpoints would be consecutive, spending two toggles to return to the same word. A short chord must flank exactly one other endpoint. If two short chords interlace, their four endpoints appear consecutively as A B A B, with cyclic rotation allowed. For \(b\ge3\) this gives a proper block of complete chords and is impossible. Hence the two endpoints of each short query flank one **long** endpoint, and no two short queries have the same host.

Delete the short endpoints. The long-core sweep must still visit distinct words: each gap between consecutive long endpoints contains a slot with all short bits zero, even if short hosts are used at both ends. Conversely, take any connected long core and insert one short chord flanking any selected host endpoint, with at most one there. The old gap states remain, and the inserted states each carry exactly one short bit. For any one inserted chord its two new states differ in the host's long bit, so the resulting membership words are all distinct.

For a long query i orient its core arc, let \(s_i\) be its number of gaps, let \(a_i\) be the number of selected hosts at its own two endpoints, and let \(b_i\) be the number of selected hosts strictly in the arc. Its inflated length in gaps is exactly
\[
                      s_i+a_i+2b_i .
\]
A host flanked in the interior gives two new endpoints; a host at the boundary gives one. Thus one can decide saturation by seeking a connected long core plus distinct hosts satisfying these explicit inequalities against \(c_i\), rather than enumerating all the short-query positions.

## Consequences and one exact nonsaturating case

- With q short and r long queries, \(q\le2r\) is necessary and is sufficient when the long ranges are unrestricted. Thus even arbitrarily long reads cannot buy full capacity if more than \(\lfloor2b/3\rfloor\) queries have range two slots. An ordinary total-incidence budget does not see this.
- If every range is between two and three slots (floored), full capacity is possible **exactly when at most two queries are short**. The interlacement degree of a chord is at most its chosen span minus one, so the graph has degree at most two and is connected; short chords are leaves. Conversely a path of overlaps has two span-two endpoints and all other spans three.
- For **exactly two long queries**, the reduced chord order is A B A B. If a hosts are chosen on A and b on B, the minimum inflated spans of A and B are respectively \(2+a+2{\bf1}_{b=2}\) and \(2+b+2{\bf1}_{a=2}\). Each long query can choose independently which endpoint of the other chord lies in its core arc. With two shorts both long caps of three suffice. With three shorts the two caps must dominate (4,5) after sorting. With four shorts both caps must be at least six. Five shorts are impossible.
- If all \(w_i/B\) are integers and full capacity is impossible, losing fewer than B candidates cannot help. For capacity strictly above \((2b-1)B\), all \(2b\) distinct gap words still occur, each with a deficit relative to B, and the total deficit is less than B. A query spanning \(c_i+1\) gaps still has mass strictly greater than \(w_i=c_iB\). Therefore the same saturation constraints apply. In particular the profile \((2B,2B,2B,4B,4B)\) has exact capacity **9B**: the full 10B is ruled out by (4,5); build the full profile with (4,5), then delete one whole B-gap from the range-five arc. The surviving words remain on single cyclic chunks and are suitable for recursive local cleanup.

Sparse incoming candidates only strengthen the range upper bounds because every tested physical edge interval contains at least its number of candidate positions. For exact attaining constructions, place B candidates consecutively in each gap of a minimal core and its host insertions; no unused physical holes are needed. The result is not a classification of arbitrary capacity below the top gap.

Exact replay on all 146,599 chord diagrams up to seven queries: toggling words agreed with the independent interlacement connectivity test. Among 41,341 connected diagrams on 3–7 queries, all host reductions and inflated spans passed. The maximal numbers of short chords were 2,2,3,4,4. With two long chords and three shorts the observed minimum cap pair was (4,5); with four shorts it was (6,6).
