# Almost half the neighbors may be marked at an untouched center

**Theorem (restricted Erdős #151).** Suppose G has maximum degree d≥16, order at least floor(d²/2), and a degree-d center v with no incident free edge. A free edge means one lying in no triangle. If at most
```
d/2 − sqrt(d)/4 − 4
```
of its neighbors are degree-d vertices incident with a free edge, then G has a safe (d+1)-set (one containing no ambient maximal clique of size at least two). There is no budget on the total number of free edges. This raises the allowed asymptotic fraction from sqrt(2)−1 to any fixed fraction strictly below 1/2. The center itself is still untouched, and the [full problem](https://www.erdosproblems.com/151) remains open.

The sharper finite test in the proof certifies k=44 touched neighbors at d=100, compared with 37 under the earlier quadratic sufficient condition. This is a comparison of certificates, not an optimality claim.

## Keep the 2×3 exclusion in the density argument

Start with [Gauss's marked-neighbor incidence estimates](https://github.com/eliottcassidy2000/math/blob/fefe719a085097160fc925798712a8e348f6135b/research/erdos151_many_touched_link_parents_20261214.md), which extend the [degree-variable no-touch count](https://github.com/eliottcassidy2000/math/blob/53c1922999419333bc80eb8f670ec6b833000e51/research/erdos151_no_touch_all_degrees_from_nine_20261214.md). Let k bound the touched full-degree neighbors of the untouched center, let x be the number of parents without simple mates, put f=floor(d²/2) and ε=d mod 2. In the absence of a safe set and for d≥2k+10, those estimates give
```
0 ≤ x ≤ k+2 ,
m ≥ f − (x+2)d + 5x − 3 − 2k − C*(x),
C*(x) = min(binomial(x,2),floor((x+ε)/2)).
```
Here m counts distinct double-free supports on the w=d−x simple parents. These estimates do not assume a bound on exterior degree below d.

The simple support graph is triangle-free because every support forces a free edge between the corresponding mates. It is also **K₂,₃-free**, by the [wedge-shore obstruction](https://github.com/eliottcassidy2000/math/blob/d2bbd1281966d90aa5500741943bee7bbd6497ce/research/erdos151_no_touch_degree_nine_no_budget_20261214.md): the two shores of such a chart would require seven exclusive blocking types in six cells. No global no-touch hypothesis is used in these two exclusions. The new step is to use both exclusions in the density estimate, instead of applying Mantel and forgetting the rectangular obstruction.

Adjacent support vertices have zero common neighbors; any other pair has at most two. Thus
```
2m²/w − m ≤ sum_a binomial(deg(a),2) ≤ 2 (binomial(w,2) − m).
```
The left inequality is Cauchy–Schwarz; the right counts unordered length-two walks by their endpoints. Solving gives
```
m ≤ U(w) = (w/4)(sqrt(8w−7)−1).
```
This improves the quadratic edge ceiling to order w^(3/2). It is not a claim about the sharp extremal constant for support graphs.

## Finite criterion and a simple explicit threshold

For w≥2, U'(w)≤(5/4)sqrt(w), by bounding sqrt(8w−7) above by sqrt(8w) and below by 2 sqrt(w). Thus for d≥10, the difference between the lower bound on m and U(d−x) decreases with x: the former loses at least d−5 per unit, exceeding the latter's loss. So it suffices to test the worst x=k+2. In particular for d≥2k+10 (and d≥10), the inequality
```
floor(d²/2) − (k+4)d + 3k+7 − C*(k+2) > U(d−k−2)
```
is an exact sufficient test, with no search over the support graphs. At d=100, k=44, the left side is 316 and the right side is less than 268.

For the headline bound, use floor(d²/2)≥(d²−1)/2 and C*(k+2)≤(k+3)/2; it suffices to compare d²/2−(k+4)d+(5/2)k+5 against U(d−k−2). Their difference decreases with real k in the stated range, by the same derivative estimate. At the largest allowed value k₀=d/2−sqrt(d)/4−4, write z=sqrt(d), w₀=d/2+z/4+2. We have d≥2k₀+10 when d≥16. By concavity of the square root,
```
U(w₀) ≤ w₀ sqrt(w₀/2) − w₀/4
      ≤ d^(3/2)/4 + d/16 + 47 sqrt(d)/32 + 2/sqrt(d).
```
The lower bound at k₀ is d^(3/2)/4+5d/4−5 sqrt(d)/8−5. Their difference is at least 19 z²/16−67z/32−5−2/z, positive for z≥4. This proves the theorem. More generally the finite comparison works whenever k≤d/2−(1/4+η)sqrt(d) for fixed η>0 and sufficiently large d. No statement at or above half is claimed: the inherited lower density bound itself loses its positive quadratic term there.
