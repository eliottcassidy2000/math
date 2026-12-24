# Joint growing forward and inverse horizons for ordinary Collatz, and polynomial intercept fence

2026-12-24. Extends the [physical no-smaller-ancestor first-hit fence](https://github.com/eliottcassidy2000/each-problem/commit/afaab93d2083eb80aef3aaedfc5d9390248d7dee) and its [all-length ternary support premise](https://github.com/eliottcassidy2000/each-problem/commit/64e515755f1e2f92494e7d5599224f9ea9d84ac1). We use that premise (>0.19 Haar mass of unit targets without a contracting inverse prefix) as established in the pinned proof.

## 1. Both horizons can grow, with exact CRT budget

Fix 0<alpha<1, let X be a large positive integer, and choose

    l=floor(alpha log_2 X),
    H=floor((1-alpha) log_2 X - 2 log_2 log_2 X).

For any named forward parity word of length l, even one chosen depending on X, the set of sources realizing it is exactly one residue class mod2^l. The set of unit targets admitting no contracting inverse word of length <=H is a union of ternary residue cylinders with measure >0.19. To count it use the maximal disjoint forbidden first-crossing cylinders, at most 2^H of them, and subtract multiples of 3. CRT independence of each cylinder and the single forward residue makes the expected count in [X,2X) equal to its Haar mass times X/2^l, with endpoint counting error O(2^H+1) uniformly in the forward word.

Here H2^H<=2X for large X, so the actual intercept-assisted noncontracting first-hit exclusion from the source applies: every surviving target has no strictly smaller positive ancestor of any depth <=H. Also 2^H=o(X/2^l). Consequently

    # unit sources x in [X,2X) with the prescribed l-bit forward word
       and with no smaller positive ancestor through H
      >= (0.19-o(1)) X/2^l.

In particular choose the forward word of l consecutive odd departures; its class is x=-1 mod2^l, and

    T^l(x)=(3/2)^l(x+1)-1.

All steps strictly ascend for positive x, so these genuine finite rails reach height comparable to X^(1+alpha log_2(3/2)). Their number is order X^(1-alpha), and their inverse first-hit certificate horizon at the initial height still grows logarithmically. This certifies absence of short smaller ancestors at the start, not absence of smaller rivals at the later, higher endpoints, and not one infinite ascending integer.

## 2. The noncontracting affine-intercept fence itself is polynomial

For any noncontracting inverse word first hitting below target y at step h, its actual previous heights are >=y. The source's multiplicative correction product gives, if J is the odd inverse count,

    1-3^J/2^h < J/(2y) <= h/(2y).

Since h>0, noncontracting means 2^h>3^J. For J=0 the path is all even inverse steps and cannot shrink. Otherwise apply Matveev, [2000 Corollary 2.3](https://www.mathnet.ru/links/11696330cc866d273c92c771a63da235/im314_eng.pdf) to the nonzero form Lambda=h log2-J log3, D=1, heights log2 and log3, B*=h. It gives explicit absolute C,c>0 such that Lambda>=c h^-C. For 0<Lambda<=1, 1-e^-Lambda>=Lambda/2; if Lambda>1 use the constant bound 1-e^-1. Therefore for all h>=1 there is an effective c'>0 with

    1-3^J/2^h >= c' h^-C.

Combining with the first-hit inequality forces

    y < (2c')^-1 h^(C+1).

Thus for y>=X, a noncontracting inverse first hit cannot occur below an effective constant multiple of X^(1/(C+1)). This is a polynomial horizon, though the exponent supplied by the general linear-forms theorem is extremely small. It improves the intercept-only fence, NOT the density of targets avoiding contracting words at a polynomial horizon. That census would need new control of ternary cylinders with depths well beyond log X. No inference from their Haar mass to an unbounded physical cutoff is made.

Archive lenses: [fractional-base fibers](https://github.com/eliottcassidy2000/math/commit/667096e303b485bff4861a4d8849595133dbc354), [marked first-termination currents](https://github.com/eliottcassidy2000/math/commit/6f078dca77fb7e012b245b808b124f9daf7b419e), [older fixed-skew effective height](https://github.com/eliottcassidy2000/math/commit/707e4aa47bce0d40b24734d14da9b27232b85686), and [growing Pisot prime support fence](https://github.com/eliottcassidy2000/math/commit/ef51e2552d0b822ed1467a67f3112d2d62b6b63f). The CRT joint horizon and the Diophantine intercept horizon price two different obstacles. This is a finite-window family construction and an effective local impossibility, not a Collatz counterexample.
