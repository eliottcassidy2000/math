# Most of the optimal repair tree's large edits have a fixed prime inventory

The [optimal-tree factorization](https://github.com/eliottcassidy2000/math/blob/fefad9ee11bf2bc8f1390f56d278574f3f95af43/research/gilbreath-minimum-fence-spanning-tree-count-and-seam-law.md) counts independent named joins. Now record which primes each join changes, ignoring the particular endpoints. Among the six joins of weights greater than two, **only two** have a variable prime set. The exact choices are:
```
weight  mandatory edits or alternative prime sets                         multiplicity
3       {29,61,67} / {29,67,71}                                          2 / 4
4       {23,37,53,67}                                                    4
6       {37,41,43,47,61,67}                                              36
8       {13,17,23,31,41,47,53,71}                                        1
10      {13,17,23,29,31,37,47,53,59,71} /
        {13,29,37,41,43,47,53,59,67,71}                                  2 / 4
13      {7,11,13,17,19,23,37,47,53,59,61,67,71}                          6
```
Each row independently selects one named join uniformly, so the prime-inventory distribution has four outcomes of probabilities 1/9,2/9,2/9,4/9. It is not a product across individual primes: for example, the weight-3 contribution to prime 61 is mutually exclusive with its contribution to prime 71, and at weight 10 all three of 17,23,31 are selected together or not at all. This correlation would be lost by keeping only expected edits per prime.

For a compact formula, let m(S) be the product of formal variables x_p over p∈S. Multiply m(S) for the four fixed rows by the two factors (m(S_first)+2m(S_second))/3 for the variable rows. That polynomial is the joint probability generating function of prime edit counts **above weight two**, for a uniformly chosen minimum spanning tree. Two-edit charts are separate independent factors, not included here.

Replay from the [61-fence census](https://github.com/eliottcassidy2000/math/blob/3d1cf9dc5681911e5f2c82d95ca2fe9c62d70e21/research/gilbreath-span-200-optimal-fence-census-and-permutation-components.md). For each w, list edges D[i][j]=w with endpoints in different components of the graph D<w. For each such edge, group the list of primes P[k] for which A[i][k] differs from A[j][k]. At each of these six weights the quotient contains exactly one two-component join, so the recorded multiplicities are the coefficients governing the choices. This is a certificate about fences, not an actual prime run.