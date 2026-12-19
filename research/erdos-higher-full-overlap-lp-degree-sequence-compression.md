# Exact compression of overlapping remainder-and-degree budgets

The [residue-resolved pair LP](https://github.com/eliottcassidy2000/math/blob/142915adc449df653d48ea8bb8745eb52c6fe1ae/research/erdos-higher-full-residue-resolved-ramification-packing.md) and the [weighted isolated-channel formula](https://github.com/eliottcassidy2000/math/blob/e31453e66f4fabf5a92abceda5cfb7955829d761/research/erdos-higher-full-minimal-degrees-weighted-isolated-channels.md) use every pair and every minimal comparison degree. In the fully **overlapping** case there is an exact way to remove the pair variables. The answer includes unequal site menus, any positive degree-dependent right-hand sides, and actual tame weights rather than a site-wise maximum.

For a leading or lower-order box with bounded discard, write the primal as
\[
 \min\sum_{i,s} z_{i,s},\quad z_{i,s}\ge0,\qquad
 y_{i,d}+y_{j,d}\ge b_d\ (i<j),\quad
 y_{i,d}=\sum_{s\in S_i} c_{s,d}z_{i,s}.
\]
Here \(c_{s,d}=(d-\gcd(d,s))/(r+s)\), and \(b_d\) is common to pairs in degree \(d\). This is an exact statement about the finite comparison LP, not a claim that allowed profiles occur at actual integer starts. If two sites have no active residue for a degree and \(b_d>0\), the primal is infeasible.

## Dual compression: endpoint charges with one balance inequality per site

Instead of a nonnegative weight on every pair for every degree, use endpoint degrees \(\alpha_{i,d}\) and solve
\[
 \max \frac12\sum_d b_d\sum_i\alpha_{i,d},\qquad
 \alpha_{i,d}\ge0,\quad 2\alpha_{i,d}\le\sum_j\alpha_{j,d},\quad
 \sum_d c_{s,d}\alpha_{i,d}\le1\quad(s\in S_i).
\]
Every pair solution gives such endpoint degrees by summation. Conversely the balance inequalities are sufficient to realize each degree's endpoint sequence by nonnegative edge weights on the complete graph without loops. To see this, take a circle of circumference \(T=\sum_i\alpha_{i,d}\), partition it into consecutive arcs of lengths \(\alpha_{i,d}\), and match each point to its antipode. No arc meets itself under this pairing except possibly on a measure-zero boundary, since all lengths are at most \(T/2\). Define edge weight \(w_{ij}\) to be the measure of points in the i-th arc whose antipodes lie in the j-th arc. Antipodal symmetry gives \(w_{ij}=w_{ji}\); summing over \(j\ne i\) returns \(\alpha_{i,d}\). For \(T=0\) use zero weights. This construction is exact for rational inputs as well.

This reduces \(\binom{k}{2}\) prices per degree to \(k\). The antipodal sweep itself constructs a sparse certificate in linear arithmetic work: merge the \(k\) arc boundaries with their antipodal translations, in cyclic order. There are at most \(2k\) refined intervals, paired by antipodes, so at most **\(k\) nonzero pair comparisons per degree**, after combining any repeated pairs. The independent [endpoint-dual derivation](https://github.com/eliottcassidy2000/math/blob/d707acab9e291a03d7e3f176ad7623abf5f2fef4/research/riemann-erdos-overlap-endpoint-dual-second-order.md) also prices lower-order ties. If structural independence is desired, choose a basic feasible realization of the endpoint degrees: its positive-edge incidence columns are independent. Each connected component of its positive-edge graph is a tree or an odd unicyclic graph. A component with two cycles has more edges than vertices, and the alternating columns of an even cycle are dependent. Conversely a forest has independent columns by leaf deletion, and an odd cycle survives that deletion with full rank (its alternating relation forces every coefficient to be zero). Thus the linear certificate can always be recovered using this sparse family of tests, even with overlap. The odd cycles here belong to the *pair-test bank for one degree*, not to the distinct [odd cycles in the active remainder menu](https://github.com/eliottcassidy2000/math/blob/02018551d38ca21c1ba86c8e5362865397e5b4d3/research/littlewood-erdos-higher-full-overlapping-pair-channels-odd-cycles.md).

## Equivalent primal description by one low site per degree

Without selecting any pair constraints, enumerate only the candidate low site \(\iota(d)\) in each degree. For each such assignment solve the LP with one scalar \(t_d\in[0,b_d/2]\) per degree:
\[
 y_{\iota(d),d}\ge t_d,\qquad y_{i,d}\ge b_d-t_d \quad (i\ne\iota(d)).
\]
Minimize the same coefficient cost, then take the best assignment. These constraints imply the original pair tests. Conversely in any feasible pair solution choose a site of smallest load in a degree and set \(t_d\) to that load truncated at \(b_d/2\). If the minimum is less than \(b_d/2\), every other site's load is at least \(b_d-t_d\). Otherwise all loads already meet the half threshold. Thus this is exact, including degrees in which the chosen low site is allowed to receive positive load. One must optimize the \(t_d\)'s together: one remainder can pay two bills, as in [the overlapping hypergraph examples](https://github.com/eliottcassidy2000/math/blob/0bcdbd6aa2253b18f4d628c03b38608647ab3634/research/hardy-erdos935-ramification-hypergraph-fractional-covers.md).

## Two checks

* The two-degree threshold-15 example has pure sites \(\{3\}\), \(\{5\}\), and mixed site \(\{1,3,5\}\). The pure sites force respectively the other site's cubic and quintic loads, at costs \(10\) and \(9/2\). They also force both loads at the mixed site. There the remainder 1 pays both at cost 8; cubic comparison alone gives that lower bound because its coefficient is at most \(2/16\). The mixed-site bound is attained by placing all 8 on remainder 1, where the quintic load is 2. The total is \(45/2\).
* For four equal sites in one isolated degree, the half solution has a dual supported on a matching, two prices rather than all six pair tests. For three equal sites the uniform sharp degree price is realized on an odd triangle; every tree realization with those three equal positive degrees is impossible because its two leaf weights already overfill the center. This explains why the sparse witness can require a cycle rather than only a forest.

The combinatorial carrier is the loopless degree cone of a complete graph. It translates the named channels into a sparse test bank without changing the analytic inputs. With growing discard and extra site penalties, the same compression works whenever every penalty depends on pair weights only through the endpoint degrees (as in the named discard bound). Neither form bounds the unrestricted start sequence in Erdős #367 or #935 by itself.
