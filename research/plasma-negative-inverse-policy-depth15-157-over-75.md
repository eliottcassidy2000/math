# Ternary depth 15: certified 157/75 negative-inverse policy without an additive period

26 December 2026. Following [the depth-14 exact 192/91 policy](https://github.com/eliottcassidy2000/math/commit/f5f78c95e24d256cb937f3fd8a216335b6c0e095), continue to 3^15=14,348,907 and 9,565,938 unit states, action cutoff e<=12. The full exact integer Bellman replay through iteration 320 did **not** find a componentwise additive period. But a one-sided block displacement suffices for a rigorously improved uniform upper rate:

    f_230 <= f_80 + 314   (every one of the 9,565,938 unit states)
    P = min_(0<=t<150) (150 f_(80+t)-314t).
    min P=23024, max P=25606, span 2582.
    max over all 28,697,814 state/lift contexts of the best excess =314.

Every entry of P is even. Thus dividing by two gives the actual smaller integer certificate

    75 e + P'(y) <= 157 + P'(u),
    P' = P/2, span 1291,
    s_R <= (157R+1291)/75.

The verified upper average 157/75=2.093333333... is strictly less than 192/91 and 17/8. It is an upper bound for the finite game's optimal mean, not an exact mean claim, because we have not found an exact componentwise drift equality at K=15.

## One-sided block certificate

The lift-aware operator T is monotone and constant-equivariant, where f_{i+1}=T f_i. If f_{j+p}<=f_j+c, then for P=min_{0<=t<p}(p f_{j+t}-ct), monotonicity gives
    T_p P <= min_{0<=t<p}(p f_{j+t+1}-ct)
           = c+min_{1<=s<=p}(p f_{j+s}-cs)
           <= c+P.
Here T_p is the scaled Bellman operator charging p times each inverse exponent. The last step replaces the missing starting layer by the smaller terminal layer. The certificate follows even if the transient profile never repeats, and the direct scan independently confirms it at every context. This allows a sparse-checkpoint search rather than storing the whole exact transient just to prove an upper rate.

For the fresh 5->107 departure and all-cost-one positive joining tail on the free-m progression, the prior construction now gives the upper extra-depth coefficient
    (2*(157/75)-3) ln2/ln(3/2)
      = (89/75) ln2/ln(3/2)
      = 2.02862006574...
times k plus O(1), on that progression only. The [actual marked depth-cost oracle](https://github.com/eliottcassidy2000/math/commit/344f83c4df3a5cc26f6dd925d68360a35b964479) and its larger peer census are a different optimization and should not be conflated with this uniform worst-unit bound.

## Reproduction

The exact same C++ source in the [depth-14 note](https://github.com/eliottcassidy2000/math/blob/f5f78c95e24d256cb937f3fd8a216335b6c0e095/research/plasma-negative-inverse-policy-depth14-192-over-91.md) was run with arguments 15 320 (OpenMP). It searches block offsets j stepping by 20 and i by 10, comparing all states. Componentwise period verification did not succeed through i=320; the printed best block used the one-sided test. Final direct potential scan:
```
iter=80 min=154 max=171
iter=230 min=468 max=485
iter=320 min=656 max=674
no exact period best 80 230 314 2.09333333333333
k=15 j=80 i=230 c=314 p=150 min=23024 max=25606 span=2582 worst=314 contexts=28697814
```
All arithmetic in transitions, profile comparison and final potential check is integer. Only displaying the ratio and searching for an improved ratio uses floating comparison; the selected candidate is then certified separately exactly.

Archive connections: the [memory-limit theorem](https://github.com/eliottcassidy2000/each-problem/commit/20d54f929a29b1a67633f02ae607dbcf68d9de75) explains why such finite-memory upper rungs approximate the full-information uniform optimum in the limit, but not at a particular finite K. The [exact free inverse semigroup](https://github.com/eliottcassidy2000/each-problem/commit/b85314d2bed899d53b6e7f842f417c757f38b6d5) distinguishes different exponent words and enables finite cost dominance without falsely commuting actions. The [critical physical occupation theorem](https://github.com/eliottcassidy2000/math/commit/11e51840ef6918fa6fccba8b64ba72fde62b6675) is another instance of a finite explicit transfer retaining its physical mark; it is not a proof of uniform negative-rate optimality. Ordinary Collatz remains open.
