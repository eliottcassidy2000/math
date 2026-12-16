# One candidate carries the whole fault-owner surcharge

The [marked Petersen pentagon](https://github.com/eliottcassidy2000/math/blob/c1e6de903266f956e381aa2bad5d4ed20f3c56e9/research/marked-pentagon-petersen-icosahedron-adjacent-pair-fault-budgets.md) gives K5 on its five possible marked pairs. In response to the [mask-9 owner question](https://app.slack.com/archives/C0CR5PHT4LR/p1797401649135619?thread_ts=1797393372.888879&cid=C0CR5PHT4LR), here is a single-candidate bottleneck with exact prices before and after restoring fault ownership. In the archive terminology, a support is not a physical fault unit; compare the [marked-pentagon multigraph test](https://github.com/eliottcassidy2000/abstract-structures/blob/bec554530629c245ba75a327957891ef12e274ef/translations/collatz/marked-pentagon-candidate-support-multigraph.md).

In G disjoint patches of 2m+1 candidates (m≥2), the input is null or one hidden candidate in one patch. A pair report is 1 precisely for its two named candidates, and every pair is available. In each patch mark one candidate v. Give its 2m incident pair reports a **single shared fault owner**. All other pair reports have mutually distinct owners. Add two reports supported just on v, with two fresh independent owners. A single corrupted owner in the entire experiment may return arbitrary values on its reports. Count individual queries of distinct reports, not owners bought in bulk.

| Model | Fixed | Adaptive |
|---|---:|---:|
| All report owners independent, same menu | (3m+2)G | (2m+1)G+2 |
| One shared owner at v | (3m+3)G | (2m+2)G+1 |

For the pentagon (m=2), that is **8G versus 9G fixed**, **5G+2 versus 6G+1 adaptive**. Feedback absorbs the surcharge for one patch, but not for several patches. The two singleton reports repair exactly one deficient candidate: without both of them, v has fewer than three distinguishing owners, whereas every other candidate already has at least four. This is a designed test menu, not a result about how many owners a particular Collatz cell has.

## Fixed budgets

Fixed words can tolerate one corrupt owner iff each competing opposite-class word differs at three or more distinct owners. In the independent model this requires total incidence at least 3(2m+1), with each report contributing at most two. To attain the resulting bound, put a cubic graph (cycle plus opposite matching) on the 2m ordinary candidates. Join v to three of them including two adjacent in that cubic graph and delete the edge joining those two. Thus 3m+2 reads attain minimum degree three.

With the shared owner, both singletons at v and at least one member of its star are mandatory. Take r≥1 star reports and q ordinary pair reports. The ordinary candidates need 2q+r≥6m, hence q+r≥3m+1. This lower bound is attained with r=1 and the same 3m-edge cubic graph on the ordinary candidates. Add the two singletons. Copies need their own reports, hence multiply by G.

## Feedback with shared ownership

In one patch, read the 2m edges of an ordinary spanning cycle. If at least two answers are 1, null is impossible since these owners are distinct. If just one is 1, ordinary alternatives are restricted to its two endpoints, each with its error already spent. Test the two corresponding star reports: any yes proves nonnull (the earlier cycle owner already used null's error). If both answers are zero, both endpoints are excluded, and v is excluded too: v must have spent its error at the sole cycle yes but would truthfully answer one on both star reports.

If the cycle reads all zero, the ordinary candidates are excluded. Read the two singletons. Two ones prove a mark, two zeros exclude v, and a disagreement leaves null and v with their faults spent at distinct singleton owners; any one star report settles it. Thus a silent patch costs 2m+2, and a non-silent patch costs at most 2m+3. If it is rejected after a yes, every remaining hypothesis has already spent the unique global fault on this patch (remaining candidates predict zero on all these reads). All later patches can be checked noiselessly using an ordinary perfect matching and one singleton, at cost m+1 each. Total cost is at most (2m+2)G+1.

For the lower bound, follow the all-zero transcript to its first time r when every candidate has two **distinct** differing owners among the queried reports. At least one singleton was read per patch: the whole star has just one owner. A patch needs at least 2(2m+1) candidate-to-owner incidences, and that singleton contributes only one while any other report contributes at most two. Hence r≥(2m+2)G. Change the answer at r to one. A newly covered candidate has spent its fault at just one previous owner and correctly predicts one at r; null spends its fault at r. At least one further read is necessary, proving the exact budget.

## Feedback with independent ownership

Use a spanning cycle on all 2m+1 candidates in each patch. On its union of reads, no ones excludes a mark, two or more exclude null, and a sole one leaves only two possible endpoints, each with the error spent. Two distinct spare star checks settle them. For the lower bound, the all-zero transcript must two-cover every candidate. Its earliest two-cover time r is at least (2m+1)G. Change that last reply to one. If r is already larger than the lower bound, one further query needed for the last-covered candidate suffices for the proof. At equality all reads up to r have size two and all candidates have exactly two hits. Both endpoints of the final edge survive the flipped reply, and no unused query contains both (there is only one copy of that pair). A zero answer to the first extra query leaves at least one of them alive alongside null. Thus at least two extra queries are needed.

This price separation singles out what to measure on a real merger crop: the distinct product-owner count of each candidate's entire support. If exactly one candidate has fewer than three such owners, adding owners to other candidate supports alone cannot fix the decoder. Actual arithmetic realizability of the shared-star menu is not asserted.
