# Six alternating runs: exact two-batch pooled cost with only erasures

On the six-run circle, allow repeated circular-interval reports and up to s marked erasures, with no lies. Put D=s+1. The exact two-batch guard cost is

    ceil(3D/2) + 1[D ≡ 2 mod 4].

The first values for s=0,1,2,… are 2,4,5,6,8,10,11,12. This settles the pure-erasure axis of the [six-run problem](https://github.com/eliottcassidy2000/each-problem/commit/92112418207a59af5c8e7f1e38e5f47a4d572449), sharpening the [one-semicircle upper bound](https://github.com/eliottcassidy2000/math/blob/bd302fc2f999c465f3e090f8ef5d9842199c9fbe/research/gilbreath_six_circular_runs_two_batch_semicircle.md). It does not assume the reports are single physical labels.

## Lower bound for an arbitrary opening

Let its size be t. It distinguishes the six adjacent opposite pairs at most 2t times in total. An adjacent pair has first-batch distance d≤floor(t/3). If d≤s, erase exactly those distinguishing reports and answer all others truthfully on both candidates. Afterward the pair needs at least D−d more reports, so total cost is at least

    D + ceil(2t/3).

For t≤s, another adversary erases the entire first batch. Six boundary distances at remaining distance D−t force exactly 3(D−t) additional reports, hence cost at least 3D−2t. To minimize the two lower bounds it suffices to consider t below the stated optimum, since larger t already costs that much. In this range d≤s (also for s=0). If t>s, the second lower expression is ≤t and need not be separately enforced. The minimum of max(D+ceil(2t/3),3D−2t) over integer t≥0 equals the displayed formula. One direct check writes D=4q+r: use t=3q,3q+1,3q+1 or 3q+2,3q+2 when r=0,1,2,3 respectively. For each r the nearest integers on either side of the crossing t=3D/4 suffice to check the minimum, since the first expression increases and the second decreases.

## Upper bound using all three opposite seams

Choose one of those optimal opening sizes t and divide it as evenly as possible between the three antipodal pairs of boundaries. Each pair defines a semicircle report. Call the smallest copy count a=floor(t/3).

If all three semicircle types have a nonerased answer, their signatures distinguish the six runs. If none has such an answer then all t reports were erased; the standard balanced bank needs 3(D−t) further reports, matching the lower bound.

Otherwise the surviving runs lie in an arc of at most three consecutive runs. Indeed one known semicircle leaves three consecutive runs, and another semicircle meets that arc in a contiguous subset (two length-three arcs on a six-cycle cannot overlap in two components). The verdict of any interval of at most three consecutive alternating runs can be read by one interval test on those survivors. At least one entire semicircle type was erased, spending at least a erasures. Repeat that final test D−a times in the last batch, or use fewer if more erasures have already occurred. Total t+D−a=D+ceil(2t/3), as required. A type scheduled zero times is counted as missing with zero cost; this includes the smallest openings.

The extra unit when D≡2 mod 4 is integral balancing, not a different geometric obstruction. In particular with one erasure, four reports are necessary even though the real-valued balancing prediction is three.

Archive routes: [the circular contraction dictionary](https://github.com/eliottcassidy2000/abstract-structures/blob/34ec11740affb68b230cc629a5d9a6d294a8be17/abstract-concepts/circular-run-contraction-and-boundary-budget.md), [marked odd-clock arcs](https://github.com/eliottcassidy2000/math/commit/975a64347c336b5c67e3892d79b038fc225ada50), and [weighted cut-query packing](https://github.com/eliottcassidy2000/translations/commit/cff4051ae335db2d0a270a657c1651b30fd54cda). The respective roles are preserving the boundary count, retaining its marked half-turn intersections, and spending erasures on one specific cut rather than counting only reports.
