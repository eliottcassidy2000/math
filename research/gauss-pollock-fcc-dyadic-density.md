# Disjoint dyadic windows for seven distinct octahedral numbers

The [FCC window](./gauss-pollock-fcc-bcc-tetrahedral-window.md) and [collision-plane avoidance](./gauss-pollock-distinct-octahedral-window-collision-planes.md) give the following input: for dyadic a>=4 and every positive c, all but O(1) choices of integral Q in [a²/2,a²) yield a sum of seven distinct positive octahedral numbers at 6O(a)+O(c)+4aQ, where O(n)=(2n³+n)/3. The constant is uniform in a,c.

## Exact nonoverlap

At a take all 1<=c<=4a. For fixed a the targets are all distinct: 3(O(v)-O(u))=(v-u)[1+2(v²+uv+u²)], so O permutes residues at every power of two. Modulo 4a, O(c+2a)=O(c)+2a, and 6[O(2a)-O(a)]=2a(14a²+1) is 2a modulo 4a. Thus an overlap between levels a and 2a would require c_b=c_a+2a mod 4a.

Every target from a is less than (152/3)a³+(10/3)a. Levels b>=4a are separated outright by their lower bounds 6b³+2b. At adjacent levels, a shared target must be at least 48a³+4a. The smaller level could not attain it with c_a<=15a/4: its upper bound there is (8+1125/32)a³+(13/4)a. Hence c_a>15a/4. The congruence forces c_b>7a/4, so the proposed target at 2a is greater than (48+343/96)a³+4a, already above the smaller level's maximum. The windows are disjoint even before the O(1) collision misses are removed.

This is the missing distinction in an area-only calculation: adjacent real height bands intersect, but their same-residue fibers are displaced sideways by a half period.

## Exact counting profile of the candidate union

Let t=X/a³, choosing the dyadic a so 6<=t<48. Define

    J(v) = integral from 0 to 4 of max(v-(2/3)u³,0) du,
    F(t) = [J(t-6)-J(t-8)]/4.

The candidate count at one level b is b³ F(X/b³)+O(b²), uniformly in X. To see it, fix u=c/b. The interval of heights for Q contributes one fourth the length of [6+(2/3)u³,8+(2/3)u³] clipped at X/b³, in units of b². The linear terms from O and the integer roundoff together cost O(1) per c. Summing the uniformly Lipschitz clipped lengths gives the stated Riemann-sum error. F=0 for t<=6 and F=2 for t>=152/3. Thus levels b>=2a contribute nothing, a/2 contributes a³ F(8t)/8, and the geometric tail b<=a/4 gives a³/56+O(1). The candidate union, and the certified subfamily after discarding collision misses, both have count

    a³ [F(t)+F(8t)/8+1/56] + O(a²).

There are only O(sum b)=O(a) collision misses altogether below X. This profile describes the exhibited family, not all possible seven-octahedral sums.

## A clean global bound

The liminf proportion of integers that are sums of seven distinct positive octahedral numbers is at least 1/25. Here are rational lower bounds for the coefficient, divided by t.

* On [6,13/2], F(8t)>=F(48)>=39/20 by counting u<=39/10 with the full interval of length 2. Then (39/160+1/56)/(13/2)>1/25.
* On [13/2,8], F(8t)=2 and F(t)>=F(13/2)>=5/96 by counting u<=1/2. Then (5/96+2/7)/8>1/25.
* On [8,48], F is concave: J' is a nondecreasing concave function on [0,infinity), so J'(t-6)-J'(t-8) is nonincreasing. Compare F(t)+2/7 with the line t/25 at the endpoints using the two bounds above. This proves the comparison throughout.

The constructed family itself has a genuinely nonconstant scale profile: at t=6 its limiting proportion is at most 1/21; at t=10 it is at least (1/2+2/7)/10 (take u<=1 in F(10)). This is a global positive-density theorem, not full Pollock coverage.

## Archive connections and next test

The [Berggren signed minors](https://github.com/eliottcassidy2000/math/commit/931df60c4fe7270cfada0154cbf5215ae621cab9) retain branch information that disappears in a bare norm. Here the extra datum is the singleton residue, rather than a child orientation. The [dyadic aliquot lanes](https://github.com/eliottcassidy2000/math/commit/a646ed3273387c8ce38b013879e201ec55c37b74) similarly separate height and phase. The old [tournament fractal-dimension session](https://github.com/eliottcassidy2000/math/commit/0cd2e05c2c7576b15bd5ab0ae4c5f36b8f9fcc2d) motivates comparing the entire scale profile rather than fitting just one exponent. The immediate test is to add the reflected shell while retaining the marked c coordinate: calculate the extra *union* mass, not the sum of the nominal window sizes.
