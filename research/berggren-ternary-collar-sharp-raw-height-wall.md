# Uniform height wall for the deep ternary parent collar

[The squarefree construction](https://github.com/eliottcassidy2000/math/blob/d217167d00907c621838aeaaa55118b33fdd0039/research/berggren-squarefree-twists-in-each-deep-ternary-volume-collar.md) gives many represented twists in each fixed collar t=m/n≡1 mod 3^J. There is a necessary wall as J grows with the twist bound. The wall is sharp for the raw quartic, not yet for its squarefree values.

Take a primitive positive pair m>n with t≡1 mod 3^J. Put M=3^J, h=m−n, x=n/h. Then h is a positive multiple of M and

    Q(n+h,n)=h⁴ f(x),      f(x)=3−4x−8x³+12x⁴.

The polynomial f has a unique minimum for x≥0, at the positive root x*=0.680143... of 12x³−6x²−1. In fact f' decreases up to x=1/3 from an already negative value, and increases strictly thereafter to infinity. The minimum c*=0.33030877... is positive, also directly from positivity of the quartic in the real parent cone. Thus Q(m,n)≥c*·3^(4J). This is asymptotically sharp, with error O(3^(2J)): take h=M and choose n within a bounded distance of x*M with 3∤n. Then gcd(n,m)=1 and m,n have opposite parity because M is odd. Taylor expansion at the minimum gives the estimate. These constructed pairs also have the exact indicated half-edge determinant valuation 2J since n, m and m+n are units at 3.

In particular no witness of the specific squarefree type D=Q(m,n) can lie in this collar if 3^(4J)>X/c* when D≤X. A coarser uniform upper count before checking squarefreeness is O(X^(1/2)/3^J): the positive definite quartic bounds m,n by O(X^(1/4)), there are O(X^(1/4)/3^J) eligible positive differences h (with no additive term needed), and there are O(X^(1/4)) choices of n. This holds for each mod-40 class or both, and counts pairs, hence also bounds distinct squarefree values. No such wall in terms of D alone is shown for witnesses with Q(m,n)=D z² and an unbounded square factor z². In that more general setting the bound is on the raw value, not on its squarefree part.
