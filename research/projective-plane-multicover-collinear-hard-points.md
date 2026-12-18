# Exact multicover for any number of collinear harder points

This combines [the one-harder-point projective budget](https://github.com/eliottcassidy2000/math/blob/6f46f9124a797bfb1a450bf52862993979fbec07/research/projective-plane-line-multicover-uniform-and-one-hard-point.md) with the newly resolved [Fano one-corner formula](https://github.com/eliottcassidy2000/abstract-structures/blob/81ec6282c8e581d87ca8d4e2aba17e026888d06a/concepts/exact-vs-noisy-traces/fano-one-harder-corner-multicover.md). The common line shared by several hard points supports a sharper exchange than treating them independently.

In an arbitrary finite projective plane of order q≥2, choose h≥1 hard points on one line L. Every point must receive at least d line incidences, and the goal is to maximize the minimum degree over those h points. Copies of a line are permitted. Set k=q+1, v=q²+q+1, and write d=kn+r with 0≤r<k. The uniform optimum is T=vn+kr. At bank size N=T+m, m≥0, put
```
t = min(n, floor(m/q)),    D = r+kt,    u = m−qt.
```
Then the maximum common hard degree is exactly
```
G_h(N) = d + u + q floor(D/h).
```
Inverting this monotone frontier gives the exact minimum bank for any requested common hard degree. The dependence is on collinearity, not a choice of coordinates or a prime-power assumption.

## Construction

Use n−t full planes. Distribute D whole pencils among the h hard points as evenly as possible, and use the remaining u copies on L. Each point receives at least one hit per pencil. Each hard point additionally receives q extra hits from each pencil centered there, and receives all u line copies. The resulting minimum is the formula. For positive ordinary demand this optimum can start with a whole pencil: take one from the full plane if present, or from the nonempty pencil packet.

## Upper bound: parallel classes on deleting the line

The line identity from the preceding proof forces every line to occur at least n−t times (using the ordinary demand). Remove these full planes. The residual bank has ordinary demand D and size kD+u.

Let a be the residual multiplicity of L. Counting hits off L gives q(kD+u−a)≥q²D, so write a=D+u−j with j≥0. Each point X on L labels a class of q other lines forming a partition of the points off L. Let H_X be the total multiplicity of its class. The total over X is qD+j. The degree of X is a+H_X. For a line M in that class with multiplicity b, its q off-line points get total degree
```
(kD+u) + q b − (a+H_X) = qD + j + q b − H_X.
```
It follows that b≥ceil((H_X−j)/q). Summing over the q lines in the class gives the critical residue restriction: if 0≤j<q, then H_X mod q ≤ j. The statement is still true at H_X<j, with residue interpreted canonically.

Put w=floor(D/h) and suppose each hard degree is ≥D+u+q w+1. Then each of their H_X is at least j+q w+1.
* If j<q, that value is above the last allowed residue in its q-block. Thus every hard class has H_X≥q(w+1). The sum required by the h hard classes is ≥q(D+1), above the total qD+j.
* If j≥q, their mean degree is at most a+(qD+j)/h = D+u+(qD−(h−1)j)/h. Since D−hw≤h−1, this is at most D+u+qw.

Both contradict the proposed improvement. Add back the removed full planes.

## Collinearity matters already in the Fano plane

At ordinary demand two and N=6, three hard points on one line have optimum common degree 2 by the formula. Three noncollinear hard points have optimum common degree 3. To attain 3, omit the Fano line disjoint from the triangle and use the other six lines once. To exclude 4, the hard triangle would need twelve total incidences, forcing every one of the six tests to include two hard points. Those are only the three secants, and their union misses the seventh point. That point could not reach the ordinary demand.

The heterogeneous comparison interpretation follows by converting lie allowances into demands using the established marked-test multicover law. The pencil prefix still attains shortest honest-rival latency without sacrificing the optimal worst-case count. This is a finite comparison-model theorem, not a statement about actual prime edges or a point-frequency law.
