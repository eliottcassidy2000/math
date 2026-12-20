# Tripled deadlines improve the exponential census-fiber construction

For slope-one flags with n named coordinates write M_n for the largest anonymous fiber in [the queue maximization](https://github.com/eliottcassidy2000/math/blob/0d5a088ec996390a844c504eaa6b10707145788f/research/project11-anonymous-flag-max-fibre-dynamic-program.md). Repeating each low deadline three rather than twice gives the sharper bound

    liminf (M_n/n!)^(1/n) ≥ (2/3)·6^(-1/3),

which is strictly above the earlier all-double constant 2^(-3/2). Among constructions with a fixed uniform multiplicity on an initial interval of low deadlines, multiplicity three is optimal. This is not an upper bound on general queue paths.

Precisely, take n=b m and repeat each deadline 0,…,m−1 exactly b times, then use zero multiplicity at the remaining deadlines. For b≥2 the rising queue at step u is (b−1)u. Its exact fiber is

    ∏_(u=0)^(m−1) binom((b−1)u+b,b).

The remaining steps merely drain the queue with weight one. For u≥1 the log factor is b log((b−1)u)−log(b!)+O_b(1/u). Summing and using Stirling gives
    
    (fibre/(bm)!)^(1/(bm)) → c_b=(b−1)/(b (b!)^(1/b)).

For a total n not divisible by b, append at most b−1 largest deadlines that occupy their named final slots uniquely; the missing factorial factors are subexponential, so the liminf bound holds for all n.

To compare the constants, c_3>c_2 and c_3>c_4 by direct integer comparisons after taking powers. For b≥4, c_(b+1)<c_b is equivalent to

    log((b+1)/(b!)^(1/b)) > (b+1) log(b²/(b²−1)).

The left side is at least (1/2)log(2(b+1)/b) for even b by bounding the lowest b/2 factorial terms by b/2 and the rest by b. For all b, the analogous bound using floor(b/2) terms yields at least (1/3)log 2. For b≥5 the right side is at most (b+1)/(b²−1)=1/(b−1), which is below (1/3)log 2 for b≥6. The remaining b=4,5 follow by direct comparison (or the same floor bound: at b=4 it gives at least log(5/4)+(1/2)log 2, and at b=5 at least log(6/5)+(2/5)log(5/2)). This proves optimality within this uniform-multiplicity family. The exact optimal exponential rate over all possible timetables remains open here.
