# A fixed absolute offset cannot synchronize arbitrarily deep signed 110 fibers

Read-only input: [Principia's public frontier](https://github.com/PrincipiaMathOrg/collatz/blob/510467f1350a1c5076a11d21118dc9fefcee12b7/agent-code/collatz-frontier/most_promising_approaches.md) separates exact fixed-depth inverse fibers from the moving minimum and the all-depth extinction claim. Its [Lean reduction](https://www.principia-math.com/api/collatz/file?path=Collatz/Reduction.lean&raw=1) separately states the boundedness and cycle obligations. This is a **signed cross-fiber** test on one explicit word family, not a proof of either open half.

Use the [ternary common-exit test](https://github.com/eliottcassidy2000/math/blob/c84980d27182112ed1f34f89e243e07a498d35a0/research/collatz-signed-cooling-common-exit-ternary-gluing.md) and [dyadic spill clock](https://github.com/eliottcassidy2000/math/blob/693264db2d2d5459716a05329b468ad740d3a95a/research/collatz-signed-110-spill-synchronization-clock.md). On the plus and minus shortcut rails put x=8^k m−5, y=8^l n+5 with k,l≥1. Their repeated (110) words are followed by exact positive even cooling lengths a,b to a common positive odd exit z. Put δ=x−y.

**Fixed-offset theorem.** For δ≠−10, every such match obeys min(k,l)≤floor(v₂(δ+10)/3). If k≠l the valuation is *exactly* 3 min(k,l). If k=l, it is at least 3k+1, and equals 3k+1 whenever both cooling lengths exceed one. The exceptional offset δ=−10 admits **no** match. Consequently the dense *relative* heights observed in [Littlewood's result](https://github.com/eliottcassidy2000/math/blob/13d6d042521a69ee5d9d715d600893e99f1e7ebb/research/littlewood-collatz-signed-common-first-drop-dense-height-ratios.md) cannot be replaced by a fixed *absolute* difference at unbounded common depth.

**Proof.** The spills satisfy 9^k m=2^a z+5 and 9^l n=2^b z−5. Both m and n are odd. Thus δ+10=8^k m−8^l n immediately gives the unequal-depth equality and the equal-depth lower bound. At equal depth, 9^k(m−n)=(2^a−2^b)z+10, which is 2 mod 4 if a,b≥2. If δ=−10, oddness forces k=l and m=n. Then (2^b−2^a)z=10, so b>a, a=1 and (2^(b−a)−1)z=5. The only possible positive gap gives b−a=1 and z=5. Then 9^k m=15, impossible for k≥1.

## Exact offset lattice for a fixed word pair

If the ternary common-exit test fails, the offset set is empty. Otherwise write K=max(k,l) and choose the odd allowed residue z₀ modulo 2·9^K. For z=z₀+2·9^K j the permitted offsets form a one-sided arithmetic progression (discard the finite range with nonpositive seeds):
```
δ = (2^a(8/9)^k − 2^b(8/9)^l) z + 5((8/9)^k+(8/9)^l−2).
step = 2 (2^a 8^k 9^(K−k) − 2^b 8^l 9^(K−l)).
```
The coefficient of z is nonzero: equality of the powers of three would require k=l, then equality of the powers of two would require a=b, impossible for opposite signs at a common exit. Thus a fixed *absolute* offset pins at most one exit for each quadruple (k,l,a,b).

In the published test k=1,l=18,a=1,b=4 the start difference is −36104853865016210 and its translate by 10 has valuation three, as required. This says nothing about earlier intersections of the paths, nor does it give a smaller representative of an arbitrary single-sign inverse fiber. The remaining issue is still to get an all-depth assertion on actual integer paths, not on a family selected after the exit is known.
