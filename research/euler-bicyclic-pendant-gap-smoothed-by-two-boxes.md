# A missing semigroup length can still give exact overhead two

The [single-box test](https://github.com/eliottcassidy2000/math/blob/6826d1f829b572e09da3a9993e477fd221f794ff/research/gauss-bicyclic-reset-smoothing-exact-semigroup.md) says a bicyclic core followed by a pendant of labels 2,q has optimal overhead one iff 2q lies in the core label semigroup S (assume the core labels all exceed 2). Here is a family where that test fails but the true cost is exactly two, rather than the orientation cost.

Write L=2q and [b]=1+z+...+z^(b−1). Suppose L is absent from S, and L−1 and L+1 both belong to S. The pendant polynomial is P=Q[2]_(z^R)[q]_(z²), where Q is the core root polynomial and R is the attachment label. Then
```
P[2]^2 = [2]_(z^R) Q ([L+1]+z[L−1]).
```
This uses [2][q]_(z²)=[L] and [2][L]=[L+1]+z[L−1]. Both summands multiplied by Q are nonnegative by the core semigroup theorem. Thus the correction degree is at most two. Degree zero fails since the coefficient of z in P is −1 (both pendant labels are >1). A degree-one correction must be proportional to [2] by the reciprocal low-coefficient test, and fails at degree L by the missing semigroup length. This proves optimality.

For infinitely many q (take odd primes), make the core K4 minus an edge, put labels L−1 and L+1 on any two vertices, and choose the remaining two labels as distinct primes greater than L+1. All six labels, including 2,q, are pairwise coprime. Every positive semigroup element is at least L−1, so L cannot be a sum of two or more labels, and it is not a label. The minimum connected bicyclic orientation correction costs L−2, because only the core contributes induced excess and deleting any one of its vertices kills that excess. Thus there is a family with true overhead two and orientation overhead arbitrarily large. For q=3, use labels 5,7,11,13 on the core; the optimal multiplier given above is 1+2z+z².

More generally the exact identity
```
[p][L] = sum_(j=0)^(p−1) z^j [L+p−1−2j]   (L≥p)
```
gives a sufficient test for a two-box correction when all the displayed lengths lie in S. It is an overlap identity, not an assertion that those individual memberships are necessary.
