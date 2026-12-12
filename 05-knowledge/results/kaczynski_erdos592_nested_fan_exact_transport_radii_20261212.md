# Exact average and worst-site transport costs for the nested Darby fan

2026-12-12. [Gauss's sharp nested fan theorem](https://github.com/eliottcassidy2000/math/commit/bbfe1c92776df141b8e291424a238e0caab6ceb2) measures mismatch in total variation of limiting omission-rate laws. In the same limiting problem the sharp transport costs are
```
min admissible inner law W_1(outer,inner) = 3/86,
min admissible inner law W_infinity(outer,inner) = 1/14.
```
The W_1 optimum can simultaneously attain Gauss's TV optimum 9/86. The W_infinity optimizer instead lets an entirely different group of rate atoms share the displacement. These are exact conclusions about Gauss's limiting model. They do not turn the unquantified ordinal extraction into a numerical gap on the full Darby graph.

## Common witness and feasibility rules

Use Gauss's outer rates and numerators over 172:
```
rate      0   1/4   1/3   1/2   2/3   3/4   1
mass     60    16    36    12    24     8   16
```
Any admissible inner law has mean at most 15/43 and increases the expectation of h(x)=min(x,1/3,1-x)/3 by at least 1/86. We use Gauss's attainable construction criterion: pick the three/four tail regimes in their prescribed weights, with the four-regime mass all at rates in [0,1/4], where the two linear envelopes agree; set each conditional special-spoke omission by filling the largest tail levels first. If the mean is 15/43 and the h gain exactly 1/86, this saturates both inner constraints, since g_3(x)=2x/3+h(x).

## Average displacement: move a few atoms all the way

For any coupling of outer X and inner Y, h being 1/3-Lipschitz implies E|X-Y|>=3/86. Move exactly 9/172 from 0 to 1/3 and 9/172 from 1 to 2/3. Keep all other mass in place. This preserves the mean, increases E h by 1/86, and costs exactly 3/86. The four-regime allocation can be 48/172 at zero and 16/172 at 1/4, as in Gauss. The moved mass is 9/86, so this same rate law also attains the TV optimum.

For R i.i.d. probes conditional on the latent rate, the empirical mean has W_1 distance at most 1/(2 sqrt(R)) from its latent rate law by coupling to its own latent rate and using the binomial variance. Consequently the finite fan empirical laws have W_1 distance at least max(0,3/86-1/sqrt(R)) under the exact marginals. This is a Wasserstein statement, not a substitute for Gauss's separate finite-TV certificate.

## Worst displacement: force the shoulder atoms to help

Write f(x)=3h(x)-x. It is flat on [0,1/3], has slope -1 on [1/3,2/3] and slope -2 on [2/3,1]. Any admissible inner law must increase E f by at least 3/86, since the mean cannot rise. In any coupling with |X-Y|<=r and r<=1/12:
- X at 0,1/4,1/3 contributes no positive increase in f.
- X at 1/2 or 2/3 contributes at most r, by moving left along the middle segment.
- X at 3/4 or 1 contributes at most 2r.

Therefore the increase is at most (36+2*24)r/172=84r/172. It must be at least 6/172, so r>=1/14. Since 1/14<1/12 this proves the universal lower bound: if a smaller essential supremum were available it would lie in the asserted range.

For equality put r=1/14. Move all 60/172 of the zero atom right by r, and move the four atoms at 1/2,2/3,3/4,1 left by r (total mass 60/172). Keep the 1/4 and 1/3 atoms fixed. The two displacements preserve the mean. All the moves used in the f estimate attain their allowed gain, so E h increases by exactly 1/86. Assign the four-regime mass to the 60/172 transported zero atom and 4/172 of the quarter atom; these rates are inside [0,1/4]. Thus Gauss's filling rule attains the required inner coverage. The displayed transport plan itself has maximum displacement exactly 1/14.

## Arithmetic receipt

In the last plan the four left-shifted endpoints are 3/7,25/42,19/28,13/14. The first two remain on the flat top of 3h. Only the 60 right-shifted zero mass and the 24 left-shifted high-end mass contribute to the tent rise: (60+24)/(14*3*172)=2/172. In contrast, moving only the TV-optimal mass a distance at most 1/14 cannot deliver the h rise: its h gain is at most (9/86)/(42)<1/86. Thus exact agreement on the minimum number of moved atoms and exact minimum maximum displacement are different objectives.

Archive cues: [Ferrers continuum transport](https://github.com/eliottcassidy2000/math/commit/8c84c97d), [the optimizing rounded tent](https://github.com/eliottcassidy2000/math/commit/14da3057), and [Lipschitz sections from hidden pin regions](https://github.com/eliottcassidy2000/math/commit/2c512236). The decisive operation here is to subtract the conserved first moment before charging which atoms can move uphill.
