# Exact Ferrers noise design to logarithmic size, and where the fractional edge goes

Write π=1−1/Q and v=1−π². A refresh design fixes independent refresh probabilities for upper entries before seeing the tile and aims to minimize the correlation of the Ferrers correction. Two exact finite-board consequences of the [rectangle spectrum](shannon_ferrers_fourier_rectangle_noise_geometry_20261210.md) and [star correction](shannon_ferrers_exact_star_correction_and_four_corner_influence_20261210.md) are:

1. For k≥2 deterministic refreshes, the only optimizers are the matchings from the first k rows to the last k columns, provided

       n > (4k+10)/min{π² v^(k−1)/4, π³(1−π)v^(k−2)/2},     n≥2k.

   In particular this holds uniformly for k≤(1−ε)log n/|log v| for each fixed ε>0 and large n. This quantifies the fixed-k [exact design](https://app.slack.com/archives/C0CR5PHT4LR/p1796943191498509).
2. For budget k+θ, 0<θ<1, k fixed, an optimum exists with k full refreshes and one fractional refresh. For sufficiently large n at fixed Q,k,θ, every such optimal extreme design is a separated matching between rows 1,…,k+1 and columns n−k,…,n. For k≥2 the fractional edge must be the **innermost pair** (k+1,n−k); the full edges may be matched arbitrarily. For k=1 either matching and either choice of the fractional edge on the two-by-two corner are optimal. For k=0 the four single-entry ties from the influence formula remain.

## Force a separated matching uniformly in k

Compare the actual spectral law to the rectangle with an ordinary independent pivot column instead of a forced one. The first comparison costs at most (n−V_n)/n≤5/n by coefficientwise domination and the exact variance. Changing the pivot column costs at most k/n for k erased entries: pay only on pivots equal to one of their columns.

Given the pivot, write down the active erased edges (those crossing it). Harris bounds the probability that the ordinary rectangle avoids them below by v to the number of active edges. If any edge spans at most 3n/4, at least n/4 pivots miss that edge, giving excess correlation at least π²v^(k−1)/4 above v^k. Otherwise all k edges span more than 3n/4, so in particular they are separated: every chosen row lies before every chosen column. If two edges share an endpoint, they cross together for at least n/2 pivots. The joint avoidance factor of that pair is v²+π³(1−π); applying Harris to this pair event and all other edge-avoidance events gives excess at least π³(1−π)v^(k−2)/2. The extreme corner matching itself has ordinary correlation at most v^k+2k/n, since all but at most 2k pivotal positions see the entire matching. Combining the two comparison errors yields the displayed sufficient bound.

For k+1 entries with one refresh of weight θ the same proof applies, with product baseline v^k(1−θπ²); the span and shared-endpoint gaps stay strictly positive for fixed weights (each contains at least the factor θ). Thus all exact optimal extreme designs are separated matchings for sufficiently large n. To obtain an extreme minimizer, hold every refresh probability but two fixed and move budget between those two. The correlation, an average of products of (1−refresh probability) over a positive spectral measure, is concave on that line segment. Move to a minimizing endpoint, iterating until at most one coordinate is fractional. This does not assert that no nonextreme minimizer ties.

## Compress exactly and order the weights

For a separated matching give the edge incident at a chosen row a refresh weight w∈(0,1]. Move its row from r to r+1 without collision and without crossing a selected column. The exact scaled loss changes by

    −w π² ∏_(chosen rows before r)(1−π² w_j)
       + w (Q−1)² Q^(-r−1).

The first term comes from the only pivot that stops seeing this edge. The second is the recovered one-row star correction. The pivot-column correction does not change: all rows still precede all selected columns, and the matching makes their row marks independent. The product is at least v^(r−1)>Q^(1−r) for r≥2, so the change is strictly negative, with a tie only at r=1. Thus any optimal matching with at least two entries has the first available rows without gaps; if a row-1 move ties while a gap remains, moving the next row still yields a strict improvement. Reverse-transpose gives the last available columns. This reflection symmetry holds for the all-one diagonal, and applies to all fixed nonzero diagonals by scaling rows to make the diagonal one, which preserves the entry-resampling law.

Now compare weights w and w' on consecutive rows r,r+1, with the same set of columns and the assignment there left unchanged. It is permissible to achieve the swap by changing the bijection to those columns. Swapping their order affects only the rectangle contribution at pivot r and the two star corrections: the scaled advantage of putting w first is

    (w−w') [π² ∏_(rows before r)(1−π² w_j) − (Q−1)² Q^(-r−1)].

It is strictly positive for w>w' and r≥2, and zero for r=1. Thus strong weights occupy earlier rows up to the first-two-row tie; the symmetric rule puts stronger weights nearer the end among columns. For k≥2 there are already two full entries, so the weak one is uniquely innermost on both axes. For k=1 both adjacent swaps tie, giving the stated exception. For separated matchings the weighted row order, weighted column order and star corrections determine the loss, irrespective of the remaining pairing, by independent row/column marks.

None of these conclusions permits choosing refreshes after looking at the tile.
