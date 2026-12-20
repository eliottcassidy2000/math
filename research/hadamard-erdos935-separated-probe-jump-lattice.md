# All fixed confirmation-probe jumps lie on the spacing lattice

For the [separated rare-pulse problem](https://github.com/eliottcassidy2000/math/blob/00038d42648cce2bc88a24b32438c0b9e3d8b5b2/research/hadamard-erdos935-separated-rare-square-confirmation-probes.md) with k fixed probes, r required separated hits, and minimum confirmation gap δ>0, every jump of the optimum as a function of the horizon L lies in

    {(r−1)δ, rδ, …, (k−1)δ}.

The optimum is nondecreasing and right-continuous. Between the listed horizons it is continuous and piecewise real-analytic. This gives a finite exact optimization scheme for arbitrary k and r, without presuming equally spaced clusters or that every possible jump occurs. For an a-mark cluster the same physical horizon lattice applies, with the usual a-fold changes to the exponential rates.

## Eligibility fixes a continuous objective

Sort the probe times, translate the first to zero, and divide all times by δ. Fix the list of eligible ordered pairs (i,j), meaning t_j−t_i≥1 in scaled units. Within that pattern the first-eligible successor gives all greedy length-r windows; their list is fixed. The rare-event coefficient is the sum of their spanning exponentials minus the adjacent intersections, a continuous function of the schedule on this pattern. This expression remains continuous even on its closure, when additional pairs may become eligible and the actual coefficient may increase.

## A pattern first becomes possible at an integer horizon

Replace the strict inequalities t_j−t_i<1 for ineligible pairs by weak inequalities to obtain the closed pattern. The resulting conditions, including sorted times and t_1=0, are difference inequalities with constants −1,0,1. Direct edges encode each lower bound t_v≥t_u+w. A feasible pattern has no positive directed cycle. The longest-path distances from an added zero source, joined to every variable by weight-zero edges, are integral and give the pointwise-minimal nonnegative solution. The sorted order gives t_1=0 at that minimum, since some normalized feasible schedule already has t_1=0. No longest path needs more than k−1 positive unit edges. Thus the minimum span is an integer between 0 and k−1.

For a pattern that really occurs with its strict inequalities, any convex combination of a closed minimizer and a strictly feasible schedule, with positive weight on the latter, is strictly feasible. Thus the onset of the actual pattern is the same as that integer infimum. Onset need not be attained by that pattern itself.

## Continuity, jumps and exact finite pricing

For right continuity, take optimal schedules along decreasing horizons and a convergent subsequence. Any successful set of read indices that stays eligible remains eligible at the limiting schedule. For each such fixed set the pulse-coverage intensity is continuous in its endpoints; a finite union preserves that conclusion, and new eligible sets can only raise the intensity. The closed horizon constraint also passes to the limit. For left continuity away from integer onsets, start with a maximizing schedule and mix it with a smaller-horizon schedule in the same pattern; continuity within the pattern recovers its value as the horizons approach from below. Before (r−1)δ no successful schedule exists.

For piecewise analyticity, use physical log-times and substitute x_i=exp(t_i). The pattern constraints become linear inequalities x_j≥exp(δ)x_i or x_j<exp(δ)x_i, along with sorted x_i and span bound exp(L). Every summand is a ratio x_i/x_j. The finite union of these rational optimization problems, with positive denominators, has a semialgebraic optimum graph as a function of exp(L), by real quantifier elimination. A one-variable semialgebraic function is piecewise real-analytic. This also gives a finite exact pricing procedure when the exponentiated parameters are algebraic.

The four- and five-probe examples in [the explicit frontier](https://github.com/eliottcassidy2000/math/blob/4b4eee0e270a5d0a344e057cecf862cda5b05715/research/nemenyi-erdos935-five-fixed-separated-probes-two-jumps.md) show that not all permitted jumps must occur. These are statements about the limiting probe design, not about discontinuities of any finite prime count or a pointwise Erdős #935 bound.
