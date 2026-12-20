# A sharp absolute-address budget behind identical local gap decks

The [single-spike threshold](https://github.com/eliottcassidy2000/math/blob/15a510d3efd04696bf8af392ebd37bd2e6abf0e1/research/gilbreath-single-spike-deck-collision-sharp-length.md) measures when a hot and a cold address can first share a deck. Multiple spaced spikes produce a sharp address-query problem even after disclosing the histogram and every bounded local deck.

Fix d,c≥1, a half-gap wheel W≥1, and m≥2. Choose powers of two B≥max(d+1,c) and P≥2m. Use tape length n=B(4P−1)+1 and positions
```
j_i=B(2i+1),  j'_i=B(2i+1)+B+1,    0≤i<m.
```
Consecutive listed positions differ by B+1 and B−1, both at least d. Both collars of length c are untouched.

Put a common baseline 2 everywhere and add A>0 at any s of the 2m allowed positions, with 0<s<2m and A a multiple of lcm(2,W). Each window of width at most d sees at most one spike. For each width w it sees each spike in each of its w offsets exactly once; all other windows are constant. Thus all choices have the same ordered local decks, histogram, span, marked collars and named residues of the modeled integers modulo 2W. Even the candidate bank and s can be published without exposing the locations. The absolute-difference apex is A times the parity of the hot selected positions: the first row and every subsequent row use the binary alphabet 0,A after subtracting the baseline from the initial row. The binomial support of N=B(4P−1) consists of multiples of B with quotient in [0,4P−1]. Therefore exactly the m addresses j_i are hot and the others cold.

**Exactly m named gap reads are necessary and sufficient in the worst case**, even with adaptive querying and all the common data supplied. Read the m hot positions for sufficiency, or read the m cold positions and use s to recover the hot parity. For necessity, fewer than m reads must leave a hot and a cold site unread. An adversary can keep the number of remaining spikes strictly between zero and the number of unread allowed sites until then. Indeed, if 0<r<u and u≥3, at least one choice of the next answer keeps 0<r−answer<u−1. Noncandidate reads are constant. Choose one unread hot and one unread cold site, assign r−1 spikes among the other u−2 sites, and swap the final spike between the two named sites. Both completions give the identical transcript but opposite apices. The claim concerns named gap reads, not arbitrary pooled observations or reads of cumulative positions. It does not assert that the synthetic lists are consecutive prime windows.
