# A consecutive-prime peak-repair gadget needs mixed directions over F₂

[Euler's peak budget](https://github.com/eliottcassidy2000/math/blob/9306ca454276592fceb4977d598cbf8413b6754a/research/euler-gilbreath-peak-budget-four-lines.md) allows one retag per strict peak with four lines. The three-line question is whether the retained child at each peak can be chosen so that the contracted comparison graph is 3-colorable. Always retaining the left child or always retaining the right child both fail on one and the same actual prime window; mixed choices repair that window at the peak lower bound.

Trial division between 2887 and 2999 gives the consecutive primes
```
2887, 2897, 2903, 2909, 2917, 2927, 2939, 2953, 2957, 2963, 2969, 2971, 2999.
```
The half-gaps are 5, 3, 3, 4, 5, 6, 7, 2, 3, 3, 1, 14. Use zero-based row:column coordinates. The eight peaks with children still subject to comparison are, in order,
```
0:6 1:6 3:4 3:6 4:1 5:2 6:2 7:2.
```
Write a bit 1 when the right child keeps its parent's mark. All-left has a K₄ on the contracted paths ending at 7:1, 7:3, 8:0, 8:1. All-right has a K₄ on the paths ending at 4:6, 5:5, 7:3, 10:1. In mask 34, keep the right children at peaks 1:6 and 5:2 only. The following is a 3-coloring, indexed by the last site of each retained path:
```
0:1=1 0:2=2 0:7=1 0:10=1 1:3=2 1:4=1 1:5=2 2:7=2 3:0=2 3:7=3 4:6=3 5:0=1 5:1=3 5:5=1 7:1=2 7:3=3 8:0=3 8:1=1 8:2=3 10:1=2
```

Exact replay: left- and right-constant plans fail; exactly 124 of 256 peak plans can be 3-colored. All 29,520 positive tapes of lengths 2–9 on the alphabet {1,2,3} also admit some optimal three-line plan; the always-left plan passes all tapes through length 8 but fails two at length 9. No global existence or counterexample to optimal three-line repair is claimed.

## Replay recipe

1. Generate the finite difference triangle from the given tape. Label each positive grid cell by its physical row and column. Add an undirected edge between adjacent positive cells in each row that feeds another comparison.
2. For each positive child above the final output, attach it to its strictly larger parent. Whenever a parent has two such children, keep only the child given by its peak bit. All unary inheritance edges stay. Contract these paths and name each contracted vertex by its final cell. Keep the induced undirected comparison edges.
3. Test three colors by assigning one of {1,2,3} to each contracted vertex in turn, rejecting as soon as an already-assigned neighbor has that color. Replaying masks 0 and 255 finds the two complete-graph certificates above; replaying mask 34 with the displayed colors verifies all horizontal edges. A deleted inheritance edge at a peak necessarily changes color because the two positive children are compared and the other child kept the parent color, so this charges exactly eight retags.
