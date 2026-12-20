# Two different cubic anchors recover an entire Legendre trace family

The [shared-coordinate tournament probe](https://github.com/eliottcassidy2000/abstract-structures/blob/03f46d8aad932301cd82c4e82a0636a43dee2b95/abstract-concepts/elliptic-shifted-double-edge-tournament-probe.md) uses one marked field vertex and two disjoint anchor edges. Let the anchors now use *different* cubics, with parameters constrained to have a fixed ratio. The resulting square-versus-nonsquare comparison recovers the trace of a Legendre elliptic curve exactly, even when every single-edge marginal vanishes. This extends [Erdős's same-parameter class identity](https://github.com/eliottcassidy2000/math/blob/31e500971b440296b3226b3b9e628211365bd712/research/erdos-elliptic-paley-double-edge-twist-class-average.md) to an independently readable elliptic signal.

## Marked reads and the two-class identity

Over K=F_q of characteristic at least five, write χ(0)=0 for the extended quadratic character. Define f_a(x)=x³+ax and U_a=Σ_x χ(f_a(x)). The four-anchor tournament construction is unchanged except that its second pair reads f_b(x+h) rather than f_a(x+h). The alternating sum of the four marked cyclic-triangle populations is therefore

    C_(a,b)(h) = Σ_x χ(f_a(x))χ(f_b(x+h)).

For r∈K×\{1}, put t_r=q+1−#E_r(K) for the smooth Legendre family E_r: y²=u(u+1)(u+r), using its projective model. For ε=±1 and any a with χ(a)=ε, the exact identity, keeping singular mixed fibers, is

    2 Σ_(c:χ(c)=ε) C_(c,rc)(2)
        = U_a U_(ra) + 1 + χ(r) + ε t_r.

In particular, if q≡3 mod 4 then U_a=0 for all a. The difference of the two class totals is **t_r** and their sum is 1+χ(r). So for a nonsquare ratio the two class totals are exact opposites, each half of a signed Legendre trace. The shift orbit transfers one relative ratio r without mixing it with other ratios.

Proof: with x=d z, C_(a,ra)(2d)=C_(a/d²,ra/d²)(2); as d ranges over nonzero elements this covers each c in its class twice. The sum over all shifts is U_a U_(ra). It remains to remove the zero-shift term. On nonzero x, cancelling x² in the character gives

    C_(a,ra)(0)
      = Σ_u (1+χ(u)) χ((u+a)(u+ra)) − χ(r).

The first quadratic sum is −1 because the roots are distinct. Indeed the ratio (u+a)/(u+ra) bijects the complement of its pole to K\{1}, and the removed pole contributes zero. The second sum is −χ(a)t_r by substitution u=av. The subtracted χ(r) corrects the lost zero of x². This proves the identity. The same-parameter case is excluded because the zero-shift quadratic degenerates, so the earlier formula rather than the Legendre formula applies there.

## Smooth genus-two comparison at nonsquare ratio

Assume q≡3 mod 4 and χ(r)=−1. Among nonzero c there are exactly two singular parameters, c=−4/r (square) and c=−4 (nonsquare). A common root away from x=0 and x=−2 would have x² and (x+2)² in K, hence x in K by subtraction. It would then satisfy (x+2)²=r x², impossible. The two listed rational collisions do occur and are distinct. The families have equal smooth class sizes.

Let v_r denote the trace of the smooth monic quartic model

    Q_r: y² = x(x−2)((x+2)²−4r).

At c=−4 the original sextic is (x+2)² times this quartic. Removing that square does not remove the missing value at x=−2: hence C_(−4,−4r)(2)=−1−v_r−χ(−32r). At c=−4/r use the analogous formula with reciprocal ratio; the two sums agree under swapping anchors because x↦−x−2 reverses their order, and the correction signs agree. Thus the **smooth normalized tournament class difference** is

    t_r + v_(1/r) − v_r.

The smooth genus-two Frobenius trace class difference has the opposite sign: for any smooth monic sextic here the trace is −1−C, with two rational infinities, and the smooth class sizes agree. Over F₇ with r=3 the full tournament totals are (−2,2) and the smooth totals (−4,2); with r=5 they are (2,−2) and (2,−4). All single-edge marginals vanish in both comparisons. Direct character sums checked 2,216 class identities and 264 smooth contrasts over all primes from 5 through 101. These are local point-count identities, not a BSD rank claim or a statement that generic mixed genus-two fibers split individually.