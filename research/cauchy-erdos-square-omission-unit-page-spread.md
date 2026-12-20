# When square two-sided omission hosts have unit page spread

In [Heraclitus's shared #600/#1033 host](https://github.com/eliottcassidy2000/math/blob/e814de11eb1b231182523e45e5fa495b2bd3e431/research/heraclitus-erdos-two-sided-single-omission-joint-floor-cap.md), each one of a vertices omits one neighbor on each of two shores. Suppose both shores have size s≥2 and measure the spread max(P_ij)−min(P_ij) of page counts over the full host. Then
```
spread ≤ 1 is attainable  iff  s divides a or a ≡ ±1 mod s².
spread  = 0 is attainable iff  s² divides a.
```
In particular the (4,3,3) joint floor/cap obstruction is a square-shore size-three obstruction. This is a classification within the stipulated host, not a solution of either Erdős problem.

## Necessity without balancing a flow

Let n_ij count omitted pairs and u_i,v_j be its margins. Then P_ij=a−u_i−v_j+n_ij, the i-th page row sums to (s−1)(a−u_i), and the page total is a(s−1)². With spread ≤1 the row totals differ by at most s. For s≥3, the u_i consequently differ by at most one, since 2(s−1)>s. Column quotas satisfy the same rule. Thus the narrow spread itself forces balanced omissions. Write a=sq+r, 0≤r<s. When r>0 there are r high-quota and s−r low-quota rows and columns.

Write P=m+Y, with m the minimum and Y binary. In the mixed-quota case, low rows of Y have a degree R and high rows have degree R−(s−1); columns have the same degrees. Thus R=s−1 or s.
- If R=s−1 the high rows and columns have degree zero. The low rows can achieve degree s−1 in the remaining square only if r=1.
- If R=s the low rows and columns contain all ones. A high row of degree one then forces s−r=1.

Set h=m−a+2q. The low-row equation gives R=q−r−s h. Reducing modulo s now forces q≡0 when r=1, and q≡−1 when r=s−1. These are exactly a≡±1 mod s². For s=2 the stated condition already includes every integer a, and page counts are a permutation of the omission counts (each spine has exactly one possible omitted pair). Constant pages in any size require u and v constant by the row identities, and then n constant by the page formula, proving the second necessity.

## Constructions

A uniform tally of t copies of every omitted pair contributes exactly t(s−1)² pages to every spine. Adding one arbitrary pair increments exactly an (s−1)×(s−1) rectangle of page counts by one, while deleting one decrements just such a rectangle. This realizes both neighboring residue families. If s|a, take a=s²t+sk with 0≤k<s; use t copies of every pair and one extra on each of k cyclic permutation matrices. This keeps the quotas equal and makes the n entries differ by at most one, so the P entries also differ by at most one. The flat case is k=0.

## Transfer ledger

- The atlas [phase-screen card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/erdos25-rational-anchor-phase-screens.md) separates a forced residue from its realization. Here the page row sum forces the residue, and explicit omission matrices close the realization; its analytic density mechanism is not used.
- [March's tournament backbone](https://github.com/eliottcassidy2000/math/commit/76613231b66a6c262d7e6687ee683c6ac67b3c4d) suggests looking at named degrees rather than total support.
- [July's T-join parity obstruction](https://github.com/eliottcassidy2000/math/commit/f08e6725375cedd4ddfc7180bcd102c8a3d242ae) warns that a lower-dimensional parity mark can survive a global summary. Here the row congruence survives, but has no topological/T-join content.
- [October's paired-cell guard degree](https://github.com/eliottcassidy2000/math/commit/31c118ba7e12c021de9912e80764c3641164828f) suggests first forcing degrees from the named local interval and then separating the incompatible extremes.

## Universal spread three, and a sharp size-ten witness

A uniform layer shifts every page count by the same amount, so reduce a modulo s². If a<s, omit a matching of a pairs: each quota is zero or one, giving spread at most two. Otherwise use balanced u_i=q+ε_i and v_j=q+ε_j, and start with the fractional omission table
```
N_ij=(u_i+v_j)/s−a/s²=(q+ε_i+ε_j−r/s)/s ≥ 0.
```
It has the correct integral margins. The fractional page values have spread at most 2(1−1/s), since each margin changes by at most one. Entrywise floor-and-ceiling rounding of N with margins retained is possible by bipartite integral flow, and the same rounding applies to the fractional page values because their difference from N is integral. Thus the final spread is at most three: for real x≤y with y−x<2, ceil(y)−floor(x)≤3.

For (a,s)=(13,10), the average page count is 1053/100. If width two were possible, its interval would have to be [9,11] or [10,12]. By Heraclitus's balancing theorem it suffices to refute the balanced quotas, seven ones and three twos on each shore. In [9,11] the low–low baseline already equals 11, so no omission can lie there. Seven low quotas cannot fit into a total high-column quota of six. In [10,12] the high–high baseline is 9, so each high row would need three omissions just to satisfy its three high–high floors, but has quota two. This proves sharpness of the uniform bound three.
