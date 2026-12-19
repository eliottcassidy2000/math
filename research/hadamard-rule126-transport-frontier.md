# The Rule 126 stationary-versus-bottleneck frontier has an exact greedy solver

For the fixed public single-cell Rule 126 crossing and panel families, the two endpoint optimizations are known: [minimum possible moved mass](https://github.com/eliottcassidy2000/math/blob/6d0e6933c43789f1360e89168bdadd4e88cad0b2/research/rule126-crossing-panel-exact-column-transport.md), and [minimum bottleneck with or without insisting on that moved mass](https://github.com/eliottcassidy2000/math/blob/1615412e6e51593eda3f10e31f3e7b0fcdb3dc02/research/hadamard-rule126-stationary-bottleneck-limit.md). The following gives **every intermediate point** without constructing a triple-to-triple bipartite graph. It is valid for any two ordered multisets whose source CDF dominates their target CDF. All frontier points can simultaneously attain the minimum total displacement.

Let a_i,b_i be the source and target masses in columns 0 through n−1, with inclusive prefixes A_i,B_i (empty prefixes at −1). Let c_i=min(a_i,b_i). Fix displacement cap h≥0. Without stationarity constraints the cap is feasible iff A_i≤B_min(i+h,n−1) for every i. A choice of stationary reservations s_i≤c_i is feasible iff
```
    sum_{i<j≤min(i+h,n−1)} s_j ≤ B_min(i+h,n−1) − A_i  for every i.
```
Indeed, deleting the reserved pairs from both histograms leaves every original source-minus-target prefix unchanged, so sorted residual pairing never goes left. Its deadline test is exactly the displayed inequality. Conversely, in any bijection meeting h, deleting its diagonal leaves a residual bijection meeting h, and the same prefix deadlines are necessary. Thus optimizing at least the reserved stationary mass is enough: if sorted residual pairing adds any diagonal at an optimum it contradicts maximality of that reservation.

Write z_i=c_i−s_i for the stationary capacity surrendered. Each window (i,i+h] has a lower quota on its sum of z_i, obtained by subtracting the margin from its sum of c_i. Process the windows in increasing order of right endpoint; whenever a quota is short, fill from the **rightmost remaining capacity in that window** until it is met. To prove optimality, maintain a minimum-cost solution containing all choices already made by the greedy algorithm. At a short window, take as much of its quota as possible from that solution at the greedy-selected positions, and shift any needed remaining units from earlier positions in the current window. Earlier constraints remain satisfied by the already fixed greedy choices. A later window containing a shifted unit's old position also contains its new position, since the new position is to the right and is no later than the current right endpoint. The swap therefore preserves feasibility and total surrendered mass. This exchange proves optimality for integral capacities of any magnitude. With prefix sums, a Fenwick tree, and a predecessor structure for unsaturated bins, a cap query takes O(n log n) integer operations: each window makes at most one partial allocation, and each column saturates at most once.

The moved count is total mass minus total stationary capacity plus total surrendered capacity. The residual transport goes right, which also proves minimum total distance independently of cap. For width 8, the exact frontier is **12, 8, 6** moved triples at caps 1, 2, 3. For width 1,024:

| Max displacement | Minimum moved among 283,667 |
|---:|---:|
| 142 | infeasible |
| 143 | 93,849 |
| 160 | 82,820 |
| 192 | 67,692 |
| 224 | 59,850 |
| 256 | 58,660 |
| 288 | 56,158 |
| 320 | 51,730 |
| 343 | 49,628 |

[Standalone replay](../04-computation/hadamard_rule126_transport_frontier.js) checks 8,820 tiny ordered instances against exhaustive bijections and computes larger widths from the signed carry reader. This does not settle a Rule 30 prize or Gilbreath's conjecture, and it does not assert convergence of the interior of the frontier.
