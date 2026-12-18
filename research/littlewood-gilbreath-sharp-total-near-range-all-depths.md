# The total near-range Pascal program has an all-depth solution

For d≥3, the sharp universal factor in the total-distance bound is the central binomial coefficient: if R is the range of the input word of length d+1, A is its absolute-difference apex, and δ=R−A, then

    Σ_i dist(x_i,{min x,max x}) ≤ binom(d,floor(d/2)) δ.

The [two-flank Pascal program](https://github.com/eliottcassidy2000/math/blob/a31a6b0e43875b724477d971a8675d983bd0a992/research/gilbreath-near-range-total-error-pascal-program.md) proved this through depth 250 and provides the semi-infinite recurrence and a boundary staircase attaining the factor. Here is a supersolution that evaluates the recurrence for every depth. At d=2 the program's factor two is not the sharp geometric bound: the sharp factor is one, as in the source.

Write C(n,j)=binom(n,j), with out-of-range indices zero, and h=floor(d/2). At a state (l,r), define

    W(l,r)=max(C(d−r,l), C(d−l,r)),
    U(l,r)=C(d,min(max(l,r),h))−W(l,r).

The program's pre-spend accumulated value P(l,r) is bounded by U(l,r). A spend adds at most W, and the terminal unspent-unit cost is also W=1 at l+r=d. The proposed bound then follows at once, with equality by the existing boundary staircase. The function U represents a clipped rank budget, less the larger of the two available flank spends.

## Check the recurrence one move at a time

We have U(0,0)=0. By symmetry it suffices to check the predecessor (l−1,r), for l≥1, whose increment is C(d−l,r−1).

If l≤r, then W(l,r)=C(d−l,r) and the central-rank budget does not change. Pascal's identity makes the required inequality an equality. To identify the larger binomial, use d−l−r as the complementary lower index in both entries of W.

Now suppose l>r; the tie at the predecessor poses no problem. Let f_n(l)=C(n,l)−C(n,l−1), and put s=d−l−r. The desired inequality is

    f_(d−r)(l) + C(d−l,r−1)
      ≤ f_d(l)  if l≤h,  and ≤0 if l>h.

For both cases use

    C(d−l,r−1) = [r/(s+1)] C(s+r,r)
               ≤ [r/(s+1)] C(s+l,l)
                = [r/l] C(d−r,l−1).

This also holds at r=0. Write e=d−2l+1. Since

    f_(d−r)(l) = (e−r) C(d−r,l−1)/l,

adding the upper bound for the second term gives at most e C(d−r,l−1)/l. For l≤h we have e≥0, so this is at most e C(d,l−1)/l=f_d(l). For l>h we have e≤0. This proves the supersolution and the all-depth evaluation.

The total factor is only about twice the sharp pointwise factor at large d, rather than d times as large. It measures the shared deficit budget of the named path. It gives no reason that a first leading-wall failure must be near saturation.
