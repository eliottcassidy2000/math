# Near-maximal neighbors cannot concatenate in the two-rail prediction

The [sharp four-step envelope](https://github.com/eliottcassidy2000/math/blob/e899787aeda9442148b70f73a9e63ee3a817456e/research/gilbreath_sharp_four_step_rail_guard_20261214.md) maps (A,B) to (A+2B,2A+4B). Its iterated rate is 5^(1/4). Coupling neighboring outputs gives a strict, explicit improvement: on the ray (A,2A), the eight-step envelope is bounded by
$$
\frac{173}{7}(A,2A).
$$
The resulting uniform asymptotic predicted rate is (173/7)^(1/8) < 1.493202 per row. The bound is not asserted sharp. This remains a perturbative guard for extreme rails, not a theorem that prime gaps enter a guarded strip.

## Two-step notation and a stable five-cell maximum

Normalize first to A=1, B=2. A top cell has a rail and a nonnegative defect bounded by its rail budget. Two parent rails XOR; defects subtract in absolute value when the rails agree, and add when they disagree. For a three-cell top word, equal outside rails give defect at most the absolute difference of the outside defects. Opposite outside rails give the unique-rail outside defect plus max(u,2v−u), with u the repeated-rail outside defect and v the middle defect. Hence the two-step envelope is (2,5).

Suppose a four-step rail-one output is 10−η, with 0≤η<1/2. Up to reflection, its five top rails are 01101. If their defects are (a,b,c,d,e), then
$$
 a+e\le\eta,\qquad b+2(2-c)+(1-d)=\epsilon\le\eta/2.
$$
To see this, call the three two-step outputs x,y,z, reflecting so y shares x's rail. If that rail is zero, the output is at most 5+2·2=9. Otherwise the term x+z is at most 7. If e>2c, the shared-middle envelope bounds the alternative term by 8. Only the branch 2y−x+z with e≤2c remains, and the same envelope gives x≥c≥z. Thus η=2(5−y)+(x−z) and ε=5−y≤η/2.

For y≥5−ε the middle c must have rail one: a rail-zero middle gives y≤2+2·1=4. Also y must use 2c−u rather than u, which alone gives y≤3. Thus c≥2−ε/2, the repeated outside defect u≤ε, and the unique rail-zero outside defect is at least 1−ε. If that unique outside site were b, then x≥b+c and x−z≥b≥1−ε>η. Hence b is the repeated one and d is the unique zero. The first two-step output now equals x=a+c, since b≤c. Also e is on rail one, and z≤|c−e|. Since x−z≤η, the alternative e≥2c−η is impossible (it exceeds the budget 2), so e<c and x−z≥a+e. Finally y=d+2c−b gives the second identity. All arguments scale linearly on the ray (A,2A).

## A neighboring rail-zero output loses a unit of slack

At η=0 the oriented word is the exact top word (rails, defects) = (01101;0,0,2,1,0). Extend one site right or left, retaining a rail-zero four-step output at the neighbor. The new rail is forced because the four-step XOR is the XOR of the endpoints. On the right the new rail is one, and direct differencing gives 4−v for its defect v∈[0,2]. On the left it is zero and the output is 1+v for v∈[0,1]. Thus the neighboring zero-rail maximum is at most 4.

At positive η, replace the five marked defects by the exact word, without changing the sixth cell. For fixed rails every local sum or absolute difference is 1-Lipschitz in each parent; after four rows the coordinate weights are (1,4,6,4,1). On the shared four cells the perturbation is at most 4(a+e)+6[b+2(2−c)+(1−d)]≤7η. For example on the right its actual weights on b,c,d,e are 1,4,6,4, and on the left those on a,b,c,d are 4,6,4,1. Reflection gives the same bound. Hence a rail-one output of 10−η with η<1/2 has **every adjacent rail-zero output at most 4+7η**.

## Apply the loss to both rails at depth eight

After four steps the ambient budgets are (5,10). A two-step rail-one output on this row that is 25−ε with small ε has middle rail one, middle defect c′=10−η′, one outside rail-zero defect d′, and one outside repeated defect b′. The same three-cell rule gives
$$
\epsilon=b'+2\eta'+(5-d'),\qquad \eta'\le\epsilon/2.
$$
If ε<2/7 then η′<1/2, so the neighboring bound gives d′≤4+7η′. Therefore 1≤ε+5η′≤(7/2)ε, a contradiction. This proves that **every rail-one defect at depth six is at most 25−2/7**; rail-zero defects at depth six are at most 10.

For a rail-zero defect at depth eight the outside depth-six rails agree. Its size is bounded by their absolute difference, hence by 25−2/7.

For a rail-one defect at depth eight suppose it exceeds 50−4/7. Apply the stable four-step lemma on the scaled budget ray (5,10) to the word starting at row four. Its middle depth-six defect y must be on rail one and satisfy y>25−2/7, which was just excluded. Both eight-step bounds follow, so they iterate on the same ray. An arbitrary initial uniform defect ε fits inside (ε,2ε); the at-most-seven remaining steps can be bounded by ordinary doubling. Taking the resulting upper envelope below M/2 gives a sufficient no-overflow guard at every observed depth.

## Scope and archive link

This proof works for real defect budgets, not just integer tapes. It also explains *why* the sharp four-step witness cannot simply be tiled into a longer saturated cone. Compare the [archived shared-middle card](https://github.com/eliottcassidy2000/abstract-structures/blob/87482d9b4176d9e7feac4459ae8fb5dbb9a35750/abstract-concepts/gilbreath-shared-middle-four-step-rail-guard.md): instead of repeatedly widening a rectangle of independent budgets, retain the stability constraints induced by an almost-maximal cone and charge the missing amount to its neighbor. The physical absolute-difference tape agrees with this prediction only while the midpoint guard holds. The exact asymptotic predicted growth rate and the prime-gap frontier remain open.

An exploratory complete integer-grid check of all 1,953,125 top words with budgets (1,2) (rail zero: defects 0–1; rail one: 0–2) found depth-eight maxima 16 and 35. These are **lower bounds** for the unrestricted real envelope, not a proof of its exact values.
