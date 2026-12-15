# Fair fold streams: exact worst surviving width for any alphabet

This extends the [two-center fairness obstruction](https://github.com/eliottcassidy2000/math/blob/6ed48c909f4f0386b9c38edad79642074229d4ee/research/gilbreath-restricted-fold-fairness-versus-reset.md). Let C be any nonempty finite set of positive integer centers, M=max C, and start with all addresses [0,A] for A>=M. Each center acts by F_c(x)=|x-c|. Fair means every letter in C occurs infinitely often in chronological order; the chronological read of a word is its reverse application composition. The *largest* eventual width of the register image, among fair streams, is exactly
```
W = min_{c in C} max(c,M-c) = M/2 + min_{c in C}|c-M/2|.
```
In particular the full alphabet can retain ceil(M/2)+1 addresses forever, even when every center occurs with uniformly bounded recurrence gaps. In contrast its [controllable minimum](https://github.com/eliottcassidy2000/math/blob/17815fcee8eaecadf9eaf3dbf30ff7a497626ad5/research/ramanujan_gilbreath_restricted_centers_gcd_reset.md) is two addresses.

**Upper bound.** Once an address enters [0,M], it stays there. Above M each letter decreases it by at least min C. Thus every word of length ceil((A-M)/min C) maps the full register inside [0,M] in either order. Take an occurrence of a minimizing center followed chronologically by a suffix of at least that length. In address application order the suffix acts first, then the minimizing fold restricts the image width to at most W. The earlier prefix cannot enlarge the image. Rank never increases as the chronological word grows, and all images are integer intervals.

**Lower bound, with a short periodic certificate.** Put J=[0,W] and b=M-W. Each allowed c satisfies c>=W or c<=b by the definition of W. For c>=W, F_c squared fixes J pointwise. For c<=b instead use (F_c after F_M) squared: F_c(F_M(x))=|M-c-x|, and M-c>=W, so this square fixes J pointwise. Concatenate these fixing blocks, using the shorter choice in any overlap. This gives a word of length at most 4|C| whose map fixes J and whose letters cover C. Reverse it for a periodic chronological driver. Its image contains J at complete periods, and for partial periods the same width lower bound follows from chronological rank monotonicity. This also handles a singleton C.

No primality assumption enters. In particular, a claim about frequency for *every* individual center, even with bounded gaps, cannot rule out substantial survival in the bounded prime-edge model. The missing input is about the order of multiletter blocks, or about a marked initial register rather than all possible registers.

## Replay recipe

Enumerate all nonempty alphabets C⊂[1,A]; construct the word above in application order and check its action on each x=0,...,W. With allowably larger A the same word works, because the starting register still contains [0,W]. To verify the upper bound independently at small caps, build the graph of fixed-width intervals, retaining only isometric edges. A periodic witness at a given width must use a closed walk with every letter, so one strongly connected component must contain an edge of every label. This checks the existential rank result without searching over unbounded words.

Checked the fixing blocks on every nonempty alphabet with maximum M=1,...,13 (8,191 alphabets), for each address of J.
