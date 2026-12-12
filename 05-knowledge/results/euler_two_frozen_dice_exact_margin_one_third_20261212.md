# Two frozen dice have exact universal extension margin 1/3

This sharpens the k=2 case of [the general volume bound](https://github.com/eliottcassidy2000/math/commit/5e80bc47accb17eaf44209a514abdb9819c735a1), which gives 1/2 at k=2. The margin is win probability minus loss probability, for a single roll. The two old dice may be chosen to realize either old strict orientation. A new die is allowed to depend on the requested pair of signs.

## Witness

Take old dice (4,4,8) and (2,6,6). Their comparison has win probability 5/9 for the first die, with no draws. Against them the new die can achieve

    faces (1):    (−1,−1)
    faces (9):    (+1,+1)
    faces (5):    (+1/3,−1/3)
    faces (3,7):  (−1/3,+1/3).

These margins follow by counting the 3 (or 6) equiprobable outcomes. There are no ties anywhere in these comparisons. Swapping the old dice reverses their strict edge and leaves the guarantee unchanged.

## Upper bound: a monotone comparison path cannot contain a larger centered square

Normalize the two signed margins by x↦(x+1)/2. Place the CDF jumps of the two old dice in face-value order. Their comparison path is coordinatewise nondecreasing from (0,0) to (1,1); testing a value that ties gives the midpoint of the relevant jump. Mixing face values of the new die stays in the path's convex hull. If it had margin r>1/3 in both opposite mixed-sign orthants, its convex hull would contain the points (a,b) and (b,a), where a=(1−r)/2<1/3 and b=1−a. For this last implication, one can use the support-function argument with all four orthants (the other two are guaranteed automatically by the endpoints). It suffices to handle 0<a<1/3, since any larger margin can be decreased slightly.

We prove that if the hull contains (b,a), its upper ordinate at first coordinate a is at most 2a. Pick a lower-boundary chord at first coordinate b with endpoints (x,y), (z,w) along the monotone path, x≤b≤z and y≤w. Its ordinate is at most a. If necessary, raise y and w monotonically towards 1 until its ordinate is exactly a; this can only enlarge the upper enclosure below. When x=z=b or there is a single supporting point, the upper enclosure gives y at abscissa a at most a+(1−a)a/b=2a, so assume x<z.

All points of the original path lie in the union of the three monotone rectangles before, between and after the two selected points. Their upper-left corners are P=(0,y), Q=(x,w), and R=(z,1). At abscissa a any upper hull value is bounded by one of the chords PR, PQ, QR that crosses that abscissa. Write λ=(b−x)/(z−x). Then y+λ(w−y)=a, in particular y≤a. Chord PR is bounded by 2a since z≥b.

- For x≥a, chord PQ has ordinate a+(a/x−λ)(w−y). If the coefficient is nonpositive we are done. Otherwise the maximum at fixed x occurs at the smallest feasible λ, i.e. z=1. Indeed w−y≤min(a/λ,b/(1−λ)), and multiplying either bound by a/x−λ gives a nonincreasing function of λ where the coefficient is positive. Put d=(b−a)/b, so a<d<b. When x∈[a,d] the bound with z=1 is a²(1−x)/(x(b−x)). The derivative of the factor (1−x)/(x(b−x)) has sign −b+2x−x², which increases on this interval; the maximum is at an endpoint. Both endpoint values are ab/(b−a)≤2a. When x∈[d,b], the bound is 1−(b/a)(1−x)(1−a/x), a convex function of x; the endpoint values are ab/(b−a) and 2a.
- For x≤a, chord QR is increasing in w. Now λ≥(b−a)/b>a, so w≤a/λ. Substitution bounds its ordinate by a(z−a)/(b−x)+(a−x)/(z−x). This is convex in z, so take z=b or z=1. At z=b the expression is decreasing in x and its value at x=0 is 2a. At z=1 the derivative in x has the sign of a/(b−x)²−1/(1−x)². Since (b−x)/(1−x) decreases, that derivative can only change from negative to positive. The endpoint values in x are 2a and ab/(b−a)≤2a.

Thus the northwest target (a,b) is impossible because 2a<b. This proves the sharp 1/3. The geometry uses the position of two opposite corners, not the total area of the comparison hull; the latter alone is too weak. It does not identify the optimal constant as the number of anchors grows.
