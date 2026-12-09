# Three phase overlaps need more than the maximizing cut and first deficit layer

The [phase comparison law](structural_laws_for_ramified_transport_20261209/README.md) shows that local optimal maps compose optimally exactly when their maximizing cut sets intersect. That criterion answers a Boolean question. It does **not** follow that the near-maximal cuts, even together with every locally optimal monomial Smith list, determine the quantitative loss.

Write a phase profile by its multiplicity vector at phases \(0,1,2,3\). Consider two chains of rank three:
\[
\begin{aligned}
\mathcal A:&\ (0,0,2,1)\to(0,0,1,2)\to(0,3,0,0)\to(0,1,0,2),\\
\mathcal B:&\ (0,0,1,2)\to(0,0,0,3)\to(0,2,1,0)\to(0,0,1,2).
\end{aligned}
\]
For a link \(A\to B\), define its cut deficit \(g(r)=\max D-D(r)\), where \(D(r)=\#(A<r)-\#(B<r)\). The local data are:
 
| Link | Cut deficits in chain A | Cut deficits in chain B | Local determinant valuation | All optimal monomial Smith lists, either chain |
|---|---|---|---:|---|
| 1 | \(1,1,1,0,1\) | \(1,1,1,0,1\) | 3 | \((0,0,3)\) |
| 2 | \(0,0,3,2,0\) | \(0,0,2,3,0\) | 5 | \((1,2,2)\) |
| 3 | \(2,2,0,0,2\) | \(2,2,0,0,2\) | 4 | \((0,2,2)\) |

These are direct prefix counts; the Smith lists follow by testing the six matchings with entry valuations \([a-b]_4\). In particular the clipped arrays \(\min(g,2)\) agree on every link, so one cannot distinguish any of the maximizing cuts or the entire layer at deficit 1. All three local valuations sum to 12 in both chains. But
\[
 \min_r\sum_j g_{\mathcal A,j}(r)=2,\qquad
 \min_r\sum_j g_{\mathcal B,j}(r)=3 .
\]
The path cost minus the direct endpoint cost is four times this minimum (subtract the prefix maxima in the general law). Thus the direct endpoint valuation is 4 in chain A and 0 in chain B. Chain B is actually a closed loop. The ambiguity already occurs with one fixed tame phase clock, not because the two models use different primes or periods.

## A finite-budget repair

The full deficit vector is a composable readout. Equivalently, to decide whether quantized excess cost is at most \(H\) wraps, keep \(g_H(r)=\min(g(r),H+1)\) on each edge and combine by **saturated addition at each cut**, then take the minimum over cuts. This gives the exact excess if it is at most \(H\), and correctly reports overflow otherwise: nonnegative terms lost by clipping already exceed the budget. In this task no full matrix has to be retained merely to test a known budget.

A fixed clipping depth cannot recover unbounded quantitative loss in general. Replicate every phase multiplicity in the example by a factor larger than the chosen depth: local valuations still agree, the clipped link records agree, and the losses remain unequal. This last replication claim concerns the clipped cut and valuation records, not all optimal Smith lists in the replicated systems.

This is a finite comparison result, not an identification of the full mixed integral class of an absolute shtuka. It pins down which near-optimal cut data a proposed gluing record must at least be able to recover.
