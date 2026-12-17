# Exact longest arithmetic-progression lifetime at even mark diameter

Complete the [Euclidean first-zero clock](https://github.com/eliottcassidy2000/math/blob/2f03cefacb35d3c1c29ee45b0b9c745b44eabdf6/research/gilbreath-three-phase-arithmetic-progression-euclid-clock.md). For every even diameter M≥8 the longest first-zero depth on an arithmetic-progression base is **3 floor(M/4)+3**. For M≥16 the unique minimizing-distance parameter that attains it is v=M/2−1, where v=min(u,M−u) for the marks (0,u,M). Small even diameters M=2,4,6 instead have depths 2,6,7. At M=8,10,12,14 the maximizing v sets are {3}, {3,4}, {5}, {3,6} respectively. This optimizes the arithmetic-progression base only, not the worst base in the universal lift.

Write a=3v, b=M−2v. The first-zero depth for nonsymmetric marks is 3 plus the Euclidean quotient sum E(a,b). For v=M/2−1, b=2 and a=3M/2−3. An even a contributes a/2 quotients in sum, and an odd a contributes floor(a/2)+2. Either way E=3 floor(M/4) at this candidate.

For the upper bound use E(x,y)≤max(x,y) on positive integral pairs. Indeed for x≥y, division x=qy+r gives E=q if r=0, and otherwise induction gives E≤q+y; more sharply E(y,r)≤y still gives this last bound, while to prove E≤x note q+y≤x whenever r>0 since x=qy+r and (q−1)(y−1)+r−1≥0. Thus for arbitrary x≥y we have the useful E(x,y)≤x/y+y. If b≥4 and a≥b, substitute a=3(M−b)/2, getting
```
E(a,b) ≤ 3M/(2b)+b−3/2,   4≤b≤3M/5.
```
The function is convex so its maximum over that interval is at an endpoint: max(3M/8+5/2,3M/5+1). If a≤b instead, substitute a=3v to get E≤M/(3v)+3v−2/3 on 1≤v≤M/5, bounded by max(M/3+7/3,3M/5+1). For even M≥16, all three endpoint expressions are strictly less than 3 floor(M/4), except that the bound 3M/5+1 at M=18 is 11.8<12 and at M=16 is 10.6<12; uniformly one can use M≥18 and 3 floor(M/4)≥3M/4−3/2, then check M=16 directly in the same endpoint bounds. This excludes every b≥4 at those diameters. Symmetric marks already fail at depth two. For M≤14 direct Euclid on v=1,…,M/2−1 gives the finite list above.

Thus within this special base, replacing the best odd diameter by its even neighbor gives a genuine two-adic oscillation, since the sharp end case changes the final Euclidean divisor from one to two. An admissible mark period for the actual prime-gap array does not follow from this model.
