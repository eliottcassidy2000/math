# Six deletions expose spurious gains, but none is legal

This extends the [five-deletion certificate](https://github.com/eliottcassidy2000/math/blob/361f462ad99092a34b599865385409a2a713ca88/research/erdos600_order62_connected_repair_certificates_five_20261214.md) for the fixed order-62, 648-edge graph. It does not settle the unrestricted comparison, for which [the cap-one bound of 651](https://github.com/eliottcassidy2000/math/blob/13012b5dc87f1fd603d680e4d4b46057553222ec/research/erdos600_order62_cap_one_upper_651_20261214.md) makes 652 a sufficient cap-two target.

Among 519,720 connected six-deletion supports, the counts by number of individually upper-eligible new edges are:

| eligible | supports |
|--:|--:|
| 1 | 107176 |
| 2 | 185516 |
| 3 | 198740 |
| 4 | 23064 |
| 5 | 4776 |
| 6 | 400 |
| 7 | 48 |

No other counts occur. Disconnected sets cannot gain, since each certificate stays in one component and the bound through size five applies separately to those components. A connected repair with positive gain must therefore be one of the 48 supports with seven candidates, and must insert all seven. **Every one of these 48 oversaturates an edge** (none fails by leaving an edge with zero pages). Thus the fixed witness cannot be improved after at most six old deletions. The stronger, stand-alone condition “count eligible edges” actually fails for the first time at six. It is the shared page of two or more replacements that this condition cannot see.

The replay avoids scanning certificates at every old edge: index each proper nonempty fragment of a certificate by that fragment. At a current connected support S, a new certificate's intersection with S is one of its subsets; retrieve the corresponding complements and extend if the complement is disjoint from S and still fits the budget. Certificates of size six need not enter the index: any allowed union involving one of them is already seeded. The replay computes certificates by the original monotone hitting branch, so neither the numerical table nor the rejection of the 48 uses the prior boundary census as a hypothesis.
