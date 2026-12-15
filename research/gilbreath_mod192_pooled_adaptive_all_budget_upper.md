# An all-budget adaptive upper bound for the pooled mod-192 verdict

On the five ordered bands with verdicts +,−,+,−,+, allow one report to be the XOR of two named cut bits, or a single cut bit. This is the [pooled-report menu](https://github.com/eliottcassidy2000/math/blob/d91ee0797ebd52e6b79f388c1a478bf93c600b9a/research/gilbreath-mod192-paired-label-checksum-fault-budgets.md), with repeats allowed and only the reported bit faulted. An explicit strategy needs at most
```
floor(5e/2)+2+z
```
for e lies and z marked erasures. This establishes the upper half of the finite minimax pattern for every budget. A matching all-budget lower bound is not claimed.

## Four cyclic bands suffice

View a question up to complementation as one circular interval. The two extreme passing bands are adjacent in the circle, so collapse them into a single passing band and use only queries constant on the collapsed pair. This gives four cyclic bands with alternating colors. Every pair containing one of each color is adjacent on the circle and hence a legal question. Conversely restricting the original five candidates to any four consecutive ones gives the same cyclic alternating model: the induced queries are all intervals up to complement, never the alternating parity query. Thus the two verdict games have equal optimal costs.

## Pair the more disputed of one color with the less disputed of the other

Let a=e+1. Each candidate is alive until its number of disagreements reaches a. While all four are alive, let g_+,g_- denote the gaps between the two disagreement counts within each color. Ask the mixed-color pair consisting of the higher-count candidate of one color and the lower-count candidate of the other. Ties can be settled arbitrarily. Each non-erased answer charges one candidate in each color, so after t such questions the total disagreement count in each color is t.

If both gaps are positive, either answer increases one gap by one and decreases the other by one. Their sum therefore cannot increase except at a state where one gap is zero; and each increase is by two. At such a state the nonzero gap equals the sum S, and the larger disagreement count in that color is (t+S)/2≥S, since t≥S. Before the first elimination that count is at most a−1. Also S is even, as both gaps have the parity of t. It follows that throughout this phase, including the first eliminating reply,
```
g_+ + g_- ≤ 2 ceil(a/2).
```

After the first elimination, at most three candidates remain, and one color is a singleton. Its singleton test reads the verdict directly. The numbers of further lies still possible on the two colors are bounded by the highest remaining compatible allowance per color, namely a−1 minus the smaller of the two accumulated disagreement counts. If the smaller counts are l_+,l_-, the direct binary finish costs at most 2a−1−l_+−l_- further reports. But l_++l_-=t−(g_++g_-)/2. The total is at most 2a−1+ceil(a/2)=floor(5e/2)+2. Ignore erased reports and add z. This neither identifies the precise band nor claims the same budget when physical labels cannot be reused.

## Lower bound status

The first query always admits a reply preserving some opposite-verdict pair with its full remaining budget: on the four-band cycle a mixed pair does so in both replies, and a singleton does so in its complement. That forces at least 2e+2+z total. The sharper upper bound agrees with the verified exact minimax values through e=12 with z=0, but the analytic gap for larger e is open in this note. The [localization result](https://github.com/eliottcassidy2000/math/blob/41a9c8bc7c991cf1d5c04ba9c0f59e523ade74df/research/gilbreath-five-band-localization-arbitrary-binary-pools.md) is different: it must recover the band and costs 3(e+1)+z even with arbitrary binary questions.
