# Exactly how a slicing profile can split its factorial grid budget

The [joint factorial bound](https://github.com/eliottcassidy2000/math/blob/3d63bb2f0aef0117b3c9e6ddfba93041ba816ffb/research/heraclitus_mondrian_module_grid_type_and_joint_factorial_budget.md) says that for an equal-area \(k\)-leaf slicing profile, the normalized axis-denominator lcms obey \(d_xd_y\mid k!\). Even at one prime the budget is not freely transferable. **At \(k=p^2+1\) the first missing splits occur: a profile saturating \(v_p(k!)\) must place that entire valuation on one axis.** The same all-on-one-axis rule holds at \(k=p^a+1\) for every \(a\ge1\); every split occurs for \(1\le k\le p^2\).

## Exact recurrence for saturation at a fixed prime

Put \(v=v_p\), \(F(k)=v_p(k!)\). Record the possible \(x=v_p(d_x)\) for which \(x+v_p(d_y)=F(k)\); the record is closed under \(x\mapsto F(k)-x\). The endpoints \(0,F(k)\) always occur, using the prime-specific one-axis comb in the linked proof. For a root that stacks children of sizes \(i,j=k-i\), put \(d=v(k)-v(i)\); the \(x\) valuation is the maximum of the children's \(x\) valuations, and the stacked \(y\) valuation is the maximum of the children's adjusted \(y\) valuations and zero. The two cases are:

1. **Both maxima use child \(i\).** This is eligible precisely when
   \[
   F(i)+d=F(k),\qquad\text{equivalently }p\nmid (k-1)!/(i-1)!.
   \]
   For each saturated child pair \((x,y)\), propose \((x,y+d)\) if its second coordinate is nonnegative.
2. **The maxima use different children.** Assign the adjusted \(y\) maximum to \(i\) and the \(x\) maximum to \(j\). This is eligible precisely when
   \[
   F(i)+F(j)+d=F(k),\qquad\text{equivalently }p\nmid\binom{k-1}{i-1}.
   \]
   Its proposed pair is \((F(j),F(i)+d)\), provided the second coordinate is nonnegative. The binomial test means that \(i-1\) and \(j\) add without base-\(p\) carries.

Include reflected axis choices and both orders of \(i,j\). These rules are necessary by following the maximizing children in the factorial bound; if \(y=0\) the pair was already an endpoint. They are sufficient because the proposed children give the stated values as lower bounds on the two parent coordinates. The other child's contribution cannot make either coordinate larger without breaking the joint bound. In the different-child case take the single-axis comb in each child, with complementary axes. In the same-child case the other child can be any slicing profile. The recurrence therefore uses no joint information across different primes; it is *not* a simultaneous multi-prime realization theorem.

## First lock, uniformly in the prime

For \(k<p^2\), write \(k=ap+r\) with \(0\le r<p\), so \(F(k)=a\). The middle splits, indexed by \(1\le b<a\), are realized as follows.

- If \(r=0\), take \(i=bp,j=(a-b)p\). Here \(v(k)=v(i)=1\), so the different-child proposal gives \((a-b,b)\).
- If \(r=1\), take \(i=bp+1,j=(a-b)p\). Here \(v(k)=v(i)=0\) and the different-child proposal again gives \((a-b,b)\).
- If \(r\ge2\), inherit from \(i=k-1\) with \(d=0\), using the same child.

At \(k=p^2\), take \(i=p^2-1\), so \(F(i)=p-1\) and \(d=2\); the same-child rule and reflection give all \(x\) from 0 to \(p+1\), also for \(p=2\).

At \(k=p^a+1\) with \(a\ge1\), same-child equality is impossible: every interval \([i,k-1]\) contains \(p^a\). In the different-child case Lucas's digit test applied to \(\binom{p^a}{i-1}\) forces \(i-1=0\) for a proper split (the other nonzero choice \(i-1=p^a\) is not proper). Hence the valuation is all on one axis. For \(a=1\), that valuation is only 1, so no split is missing yet. At \(a=2\), the valuation is \(p+1\) and all mixed splits disappear. For example at five pieces the 2-adic valuation of the product can be three only as \((0,3)\) or \((3,0)\), never as \((1,2)\) or \((2,1)\).

The recurrence was checked against direct enumeration of all attainable valuation pairs for \(k\le36\) and each prime \(2,3,5,7,11,13,17,19\) (288 size-prime cases, merging equal states using the exact axis composition). This explains a finite prime-power cutoff by no-carry structure, not a statement about nonslicing or perfect partitions.
