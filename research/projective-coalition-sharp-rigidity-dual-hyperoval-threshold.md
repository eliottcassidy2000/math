# Projective verifier rigidity extends to half the plane order

The [pencil-congruence rigidity theorem](https://github.com/eliottcassidy2000/math/blob/7ec0128be4f1775010055c6de044976cf6fa91b0/research/projective-coalition-one-layer-dual-parabola-sharp.md) ensures that near the top line allowance every optimizer is obtained by subtracting an actual multiset of lines. The hypothesis q≥t² can be replaced by **2t<q+2**, a linear rather than square-root range. At the boundary 2t=q+2 for even q, the only additional optimizers come from **dual hyperovals**, and these exist in the even Desarguesian plane. Thus the new rigidity interval is sharp there.

Work in a projective plane of order q. Let the line allowance be L=(q+1)a+r, with 1≤r≤q and a≥1, and put t=q+1−r. Assume a weighting x attains the pencil bound S=(q²+q+1)a+(q+1)r−q. For its nonnegative line slacks h_l=L−Σ_(p∈l)x_p, the identities are

    Σ_l h_l = qt,
    Σ_(l∋p) h_l = q(a+1−x_p).

These follow by double counting; they are also the identities in the linked rigidity theorem.

## A residue line needs another residue line at every point

Call a line exceptional if its slack is not divisible by q. If a line has h=qb+s with 0<s<q, then at each of its q+1 points the other lines must have total slack at least q−s, by the pencil identity. Every other line meets it in exactly one point. Thus

    qt ≥ qb+s+(q+1)(q−s) = q(b+q+1−s),

so every exceptional line costs at least q+1−t. Furthermore every point on an exceptional line must lie on at least one *other* exceptional line: otherwise its local sum is nonzero modulo q. The q+1 points on that line require q+1 distinct other lines, since each intersects it only once. Therefore if there is any exception at all, there are at least q+2 exceptional lines. Combining the two bounds gives

    qt ≥ (q+2)(q+1−t),
    equivalently 2t ≥ q+2.

For 2t<q+2 every slack is a multiple of q, so the optimizer is exactly x_p=a+1−m_p, where m_p counts the multiplicity at p of the multiset with h_l/q copies of line l. There are t copies total. Conversely every such multiset with point multiplicities at most a+1 gives an optimizer.

## Boundary classification

If q is even and t=q/2+1, equality holds in the cost comparison. A nonmultiple-slack optimizer therefore has precisely q+2 exceptional lines, each of slack q/2, and every other line has slack zero. Every point on any exceptional line is on exactly two of them: there are only q+1 other exceptional lines, and all q+1 points need one. Thus no three selected lines are concurrent, which is exactly a hyperoval in the dual plane.

Conversely, take any q+2 dual hyperoval lines. Mark each point with weight a if it is on two of the selected lines, and a+1 if it is on none. A selected line has all q+1 points on two selected lines, so has slack q/2. A nonselected line meets the q+2 lines in pairs at (q+2)/2 points and hence has slack zero. This gives an optimizer of the stated form, not obtainable from an integral multiset of t lines because of its line slack not divisible by q. In PG(2,q) for even q the [quadratic norm construction](https://github.com/eliottcassidy2000/math/blob/8275444b95ed768a59553282343b506d529ff43c/research/singleton-projective-plane-mask-defect-maximal-arcs.md) at degree two gives a hyperoval, and applying any projective duality gives the needed dual hyperoval. In order 2 this exceptional optimizer is exactly the uniform baseline plus a singleton from the Fano classification.

This is a sharp statement about optimizers of repeatable-verifier coalition margins, not about the prime-gap wall or actual shtuka sections.

## The first putative odd-order exception is impossible for q≥7

For odd q≥7, line-multiset rigidity also holds at t=(q+3)/2, the first integer not covered by 2t<q+2. Suppose otherwise. Each exceptional slack is at least (q−1)/2, so their number n is at most floor(q(q+3)/(q−1))=q+4, and is at least q+2 by the pencil argument. On a given exceptional line, at least one other exceptional line meets each point. Since at most q+3 others are available, every point is on at most four exceptional lines in total; at most one point on a given line can carry four. Also each line has a point carrying exactly two, because otherwise it requires at least 2(q+1) other lines.

For these exceptional lines put d_l=q−(h_l mod q). Then 1≤d_l≤(q+1)/2, and each nonempty exceptional pencil has total deficit divisible by q. On a two-line point the two deficits must be exactly (q−1)/2 and (q+1)/2. Since each line has such a point, those are the only two line types. A three-line point is impossible: the total of three such deficits lies strictly between q and 2q. At a four-line point it must be 2q, and exactly two lines of each type occur. Any pair of lines of the same type must therefore meet at a four-line point, and each line has at most one such point and only one companion of its own type there. Each type has at most two lines, contradicting n≥q+2. This sharpens the one-sided half-order bound in odd order, without claiming where the first odd-order exception occurs.
