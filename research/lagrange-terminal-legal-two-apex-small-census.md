# Terminal-legal two-apex probes separate all pinned boards through order seven

This is an exact finite census, not an all-order reconstruction theorem. Let the labelled spine be 0→1→…→n−1 and require **both** appended sites to lose to n−1. Among all 33,866 labelled cores at orders 3–7, the numbers of distinct responses are:

| n | boards | all one-apex terminal-legal responses | one-apex responses plus two-apex signed responses |
|---|---:|---:|---:|
| 3 | 2 | 2 | 2 |
| 4 | 8 | 8 | 8 |
| 5 | 64 | 64 | 64 |
| 6 | 1024 | 1022 | 1024 |
| 7 | 32768 | 32733 | 32768 |

In particular the terminal restriction does not introduce more collisions at orders through seven than the unrestricted one-apex peer census. Every collision at orders six and seven is resolved without using any endpoint signature containing the terminal. This extends the individual Paley pair separation in [the previous note](https://github.com/eliottcassidy2000/math/commit/5ae0f1865e94f34b1ee5055f86d45f93144bd48d). The [bridge-corrected strip update](https://github.com/eliottcassidy2000/each-problem/commit/f87fe2d786970505808ee80ac42490f4893b44b6) is indispensable: removing apex sites need not leave a valid old path.

Let E_i and S_i be old end and start counts, C_ij ordered two-path covers with first end i and second start j, and c_j their column sum. Write x,y for the outgoing signatures of two apices. The one-apex polynomial has constant H, linear S_i−E_i+c_i, quadratic −C_ij−C_ji. In the signed two-apex difference (forward apex arc − reverse apex arc), paths without the named adjacency cancel. Contract the consecutive pair in each surviving path: the contracted site's old in- and out-neighbours use (1−x,y) for forward and (1−y,x) for reverse. The result is
```
D(x,y) = (y−x)·(S+E+c) + sum_ij (y_i x_j−x_i y_j) C_ij.
```
Thus adjoining these signed readings to the first bank amounts to adjoining the nonterminal end counts (subtract one-apex linear from signed linear and divide by two) and the nonterminal skew cover entries. These are extracted using only empty, singleton, and pair signatures for one apex and empty/singleton signatures for each of two apices. No direct two-apex count or terminal edge reversal is required beyond those differences. Larger orders could have undetected collisions.

Replay: for each mask on lexicographically ordered nonadjacent pairs, compute end[S,i] by summing end[S−i,j] over j→i, with singleton base 1; compute start by reversing arcs. Compute C_ij by summing end[S,i]·start[V−S,j] over nonempty proper S. Construct both tuple keys below and count distinct tuples.
```python
U = range(n-1)
pairs = [(i,j) for i in U for j in U if i<j]
one = (sum(end[V]), tuple(start[V][i]-end[V][i]+sum(row[i] for row in C) for i in U),
       tuple(C[i][j]+C[j][i] for i,j in pairs))
two = one + (tuple(end[V][i] for i in U), tuple(C[i][j]-C[j][i] for i,j in pairs))
```

Archive parallels: [clean-cut uncrossing](https://github.com/eliottcassidy2000/each-problem/commit/1aee3db69d7d9545fd9e517c4fd898cba948c351) keeps the anchor while reducing the allowed tests; [two-port resets](https://github.com/eliottcassidy2000/each-problem/commit/4ce38bf50e6c63959f9ba3d32d64ff145e90ed87) show equal scalar Hamilton totals despite named anchor differences; the [marked determinant deck](https://github.com/eliottcassidy2000/each-problem/commit/87e1d76d63184ec569f3fb64df562c1f679b9151) keeps enough full-support coordinates to suppress repeated vertices before averaging. None is a proof of general two-apex injectivity.
