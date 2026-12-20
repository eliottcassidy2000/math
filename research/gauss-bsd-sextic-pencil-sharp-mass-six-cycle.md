# The sharp degree-six pooled pencil threshold on an elliptic cubic

This extends [Weil's quartic degree budget](https://github.com/eliottcassidy2000/math/blob/ab5192a3443f692c69123a8dc7b84ce05eb0aa16/research/weil-bsd-pencil-sector-degree-budget-sharp-quartic.md), [Neményi's triple-fiber restriction](https://github.com/eliottcassidy2000/math/blob/67dead462e304ce657bdba837b35514ce2471286/research/nemenyi-bsd-cubic-pencil-one-exceptional-triple-direction.md), and [the named double-coset sector law](https://github.com/eliottcassidy2000/math/blob/7efcf390dce1c05fd2a20c87e8178b2878dba898/research/gauss-bsd-rationality-named-sector-double-coset.md). These are sector tests for a point already supported, not a way to obtain the support or to verify all pencil transfers.

Let \(P=(x,y)\) be a point on a smooth cubic over Q, with \([\mathbb Q(x,y):\mathbb Q]=6\). For \(s\) distinct rational directions, the exact greatest possible equally weighted harmonic mean of degree-one pencil sector masses is
\[
 \begin{cases}
 \tfrac12,&s=1,\\
 \tfrac16+\tfrac1{2s},&s\ge2.
 \end{cases}
\]
In particular a two-pencil test in degree six has sharp ceiling \(5/12\), strictly below the unrestricted nonrational ceiling. Using the full sector mass means the average for a pencil value of degree \(e\) is \(1/e\), by the transitive Frobenius action and harmonic Chebotarev. Lower bounds on actual kernel masses cannot exceed these ceilings once the sector comparison is in hand.

## Two exclusive types of exceptional directions

Write \(K=\mathbb Q(x,y)\). A pencil cannot be rational: all six conjugates would then lie on a single line, impossible by the cubic intersection bound. A nonprimitive pencil has value degree 2 or 3.

1. There is at most one quadratic pencil. Two distinct quadratic fields inside K would have a degree-four compositum, impossible by the tower law. Two distinct directions taking values in the same quadratic field would put both coordinates in it. Moreover if a quadratic pencil exists, at most one cubic pencil exists. To see this let Q0 be the quadratic field and C any cubic subfield of K. Then Q0 C=K, the fields are linearly disjoint, and for a value \(z\in C\) one has \(\operatorname{Tr}_{K/Q0}(z)=\operatorname{Tr}_{C/\mathbb Q}(z)\in\mathbb Q\). Two nonparallel cubic pencils span the whole rational direction space. They would force the trace of every pencil to be rational, whereas the trace of a nonrational value \(z_0\in Q0\) is \(3z_0\). The quadratic direction and two cubic directions therefore cannot coexist.

2. With no quadratic pencil, at most three cubic pencils exist. If there are two, each partitions the six conjugates into three equal-value pairs, a perfect matching. Their edge sets are disjoint: two nonparallel linear forms determine both coordinates. The union of two disjoint perfect matchings on six vertices is one alternating six-cycle (a smaller even cycle would leave just a two-cycle, which would have a shared edge). The faithful transitive action on the six conjugates preserves the two colors and hence lies in the color-preserving dihedral group of the cycle, of order six and isomorphic to S3. It is therefore regular, \(K\) is itself Galois with group S3, and has at most three cubic subfields, corresponding to its three order-two subgroups. Each subfield can host at most one pencil because two such directions would put both coordinates in it.

Relative to the baseline \(1/6\) per direction, one quadratic pencil adds \(2/6\) and each cubic pencil adds \(1/6\). The mutually exclusive budgets above give at most \(3/6\) total bonus, or \(2/6\) for a single direction.

## Sharp examples, and an exact six-cycle on a smooth Weierstrass cubic

For the menu with one quadratic and one cubic pencil, take \(a^3=2\) and \(P=(a,\sqrt3)\) on \(y^2=x^3+1\). The point field is the degree-six compositum of the rational cubic and quadratic fields; the y-pencil has degree two, the x-pencil degree three. The same example proves sharpness for all \(s\): include y alone for \(s=1\); include x and y, then any additional primitive directions, for \(s\ge2\).

The other extremal pattern is genuinely attained. On
\[
                    y^2=x^3-3x-4
\]
take \(P=(a-1,a\sqrt{-3})\), \(a^3=2\). Its point field is the splitting field of \(u^3-2\). The three rational directions \(x,-x+y,-x-y\) have values \(a-1,\ 2a\zeta+1,\ 2a\bar\zeta+1\) with \(\zeta=(-1+\sqrt{-3})/2\). They are three distinct cubic pencils, and any first two yield the alternating six-cycle described above. With three or more pencils this equally attains the sharp pooled threshold, but none of its exceptional directions is quadratic. The same total sector budget can thus come from two distinct marked geometries.
