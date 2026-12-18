# Two wrong chord reads: the additive three is unavoidable

After a clean anchor, let r be the number of unresolved side bits. Chord queries give pair parities, and the answer may be wrong on at most two queries. Count only the extra queries. For every even r≥14 the exact worst-case adaptive budget with fresh pairs is 3r/2+3. For odd r≥15 the lower and upper bounds differ by one.

The [two-cycle construction and its odd extension](https://github.com/eliottcassidy2000/math/blob/055b42cdefa24018a2530b484cd5467a2047e649/research/dark-circle-adaptive-two-error-three-overhead-all-large.md) provide the upper bound. Here the lower bound permits fully adaptive queries from step one, not just a fixed cubic first bank. It even permits rereads.

For a circle lower bound, choose distinct folded radii strictly between 0 and the antipodal radius, all on the same side for the base word. All sign words are legal, with global complement identified. A comparison of two different unresolved labels has exactly two possible physical readings according to their parity, and an adversary can restrict a wrong reply to the other reading. Reads of known anchor distances convey no parity and can be omitted; in degree counting they can also just be treated as dummy reads contributing zero. The model here is the clean-anchor comparison phase, with no trusted side bits given.

## Count reachable transcript leaves, not just surviving candidates

If a prefix is compatible with word w and it has spent d(w) lies, then in k further binary reads it can generate at least Σ_(j=0)^(2−d(w)) binom(k,j) transcripts. Pad branches to depth k if necessary. Distinct error-position sets yield distinct transcripts even with adaptive questions: at the first differing answer the chosen question is identical. Different surviving words need disjoint sets of leaves. This is the same transcript-counting principle as in the [one-error sharp budget](https://github.com/eliottcassidy2000/math/blob/90510b08b74242fdc8629adf0ddb56cd81161216/research/cauchy-dark-circle-adaptive-one-error-all-sizes-ear-construction.md), used here at an internal node with unequal lie budgets.

Run the strategy on the truthful zero word, and let d_v be the number of parity queries incident to label v in its prefix. The singleton flip at v has spent exactly d_v lies on that prefix. Until every label has d_v≥3, the truthful branch cannot halt. Thus it reaches length B=ceil(3r/2). Assume for contradiction the full strategy has depth at most B+2.

**Even r.** At depth B−1 the total degree is at most 3r−2. If some d_v≤1, the zero word and that flip need at least 7+4 leaves in the remaining three reads. Otherwise at least two labels have degree two; the zero word and their two flips need at least 7+1+1 leaves. Both exceed eight.

**Odd r gives a narrower interval, not an exact answer here.** At depth B−1 the total degree is at most 3r−1, so at least one singleton flip coexists with the base word. With only two reads left that requires at least 4+1 leaves, more than four. Thus B+2 is necessary. Moreover, any strategy attaining B+2 is forced at depth B−2 to have exactly three degree-two labels, all others degree three, and to query an edge between two of the three. Indeed a degree-zero label already requires 11+11 leaves with four reads. A degree-one label must coexist with another deficient label by the degree sum, requiring at least 11+5+1 leaves. Otherwise at least three labels have degree two; the truthful child must reduce that to one to avoid 7+1+1 leaves with three reads. This forces exactly three initially and the asserted query. At degree sum 3r−3 no excess degrees or dummy queries can then remain.

The selected pair must also be fresh in the no-reread model.

Combining with the same construction gives the exact even budget and the odd interval:

    r even, r≥14: D_2(r) = 3r/2+3;
    r odd,  r≥15: ceil(3r/2)+2 ≤ D_2(r) ≤ ceil(3r/2)+3.
