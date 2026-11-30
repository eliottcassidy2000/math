# Realizing the last visit coefficients

**FINITE-EXACT.** Apply the return-cofactor identities in [the two cut formulas](RETURN.md) to the candidate coefficient rows and the colored graphs retained by the signed screen.

On the 6–6 cut only two colored graphs reach the final cofactor test. Both have 31 return arcs and permanent 192. In each case all thirty-six order-five cofactor permanents are divisible by six. Thus the linear combination of cofactors giving $B_6$ is divisible by six, including its constant $3264=(48-31)192$. The candidate row requires $B_6=20561\equiv 5\pmod 6$. For each of these graphs the nearest attainable value is 20562.

On the 5–7 cut, the last row requires $B_6=9965$ and $B_1=614229$ or $614231$, according to the sign. For each graph, let $P_{ij}$ be its five-row cofactor, where $i,j$ are the omitted wide-side vertices. On any wide tournament the exact coefficient is $\sum_{i<j}P_{ij}W_{ij}$ with
\[
 W_{ij}=d_i+d_j+d_i d_j-c_{ij}.
\]
Here $c_{ij}$ is the number of common out-neighbors. Each weight lies in $[1,36]$. The upper bound follows from $d_i,d_j\le5$ unless one is 6, in which case it shares every out-neighbor of the other. The degree-square identity in the cut formula gives $266\le\sum W\le294$; the lower endpoint follows since $\sum d_i^2$ is greatest for a transitive tournament, by counting transitive triples using their source. These bounds and the cofactor gcd quickly discard many impossible targets. The code then tests every one of the $2^{21}$ labeled orientations of the seven wide-side vertices for any remaining value, stopping early only after every target on a graph has a witness. Applying the exact wide-side test to the 138 graphs retained by the signed sieve leaves these two graphs.

| Colored graph6 | Orientations of the wide side at $B_6=9965$ | Full presentations | Closest $B_1$ to 614229 |
|---|---:|---:|---:|
| `K?BFfQw}Fo^?` | 84 | 86,016 | 581,437 |
| `K?Befaw}Fo^?` | 24 | 24,576 | 554,149 |

The last computation orients the ten remaining edges of the narrow side in every way. Compute the ordinary Hamilton counts for all sixteen ways of adjoining the last narrow vertex to a fixed four-site orientation using the [exact insertion transform](../chanpak_63_group_actions_20261129/group_extensions.cpp). The code checks both prescribed width-one counts. The least distance to either target over all presentations is 32,792. This test uses labeled presentations and takes no automorphism quotient. Both placements of the wide side are covered by reversing every tournament arc.

The balanced code optionally tests actual score membership. There are 2,932 attainable labeled score vectors on a six-site side, obtained by giving one endpoint of each edge its unit of score. With the upper scores fixed, the weighted lower score ranges over a subset sum of the fifteen pairwise weight differences. This also shows that each surviving balanced graph has attainable values on both sides of 20561, from a global minimum of 17052 to a maximum of 28644.

To rerun the final filters, first use `python3 -B SCREEN.py --work /tmp/chanpak-twelve-replay` to produce the candidate rows and ID/graph6 pairs. The IDs are zero-based row indices. The Python filter reads the first two columns of each graph record. Its binary32 dot products on the wide cut are exact since all terms are nonnegative integers and even $21\cdot36\cdot120$ is below $2^{24}$.

```sh
python3 -B FILTER-cofactors.py 6 /tmp/chanpak-twelve-replay/rows-6 /tmp/chanpak-twelve-replay/signed-6 attained
python3 -B FILTER-cofactors.py 5 /tmp/chanpak-twelve-replay/rows-5 /tmp/chanpak-twelve-replay/signed-5 > /tmp/cut-signed-cofactor-5.txt
c++ -O3 -std=c++17 FILTER-endpoint.cpp -I/opt/homebrew/include -L/opt/homebrew/lib -lnauty -o /tmp/chanpak-filter-endpoint
/tmp/chanpak-filter-endpoint /tmp/chanpak-twelve-replay/rows-5 /tmp/cut-signed-cofactor-5.txt
```
