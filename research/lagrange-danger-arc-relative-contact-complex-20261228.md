# Relative danger nerves remember every two-sided threshold contact

For finite positive integer speeds, put f(t)=min_v ||vt|| on the circle and choose 0<h<1/4. Let U={f<h}, C={f<=h}. Write N_o and N_c for the open- and closed-danger nerves on the same named individual arcs, as in the [two-nerve trichotomy](https://github.com/eliottcassidy2000/each-problem/commit/dffb7429773dd98b150a46cfa2466e1794699ecc).

Call a contact t with f(t)=h two-sided if both sufficiently short punctured sides lie in U. The pair has free integral relative H1 on the two-sided contacts; it has no other relative homology. A generator is a short positively oriented segment across the contact with endpoints in U. Its connecting boundary is the open component on the right minus that on the left. One-sided contacts contribute no relative generator.

In particular, if max f=h and there are k equality points, take the k open components in their oriented cyclic order and label the contact c_i between component i and i+1. Then the exact sequence, with the literal contact bases, is

    0 -> Z -> Z^k -> Z^k -> Z -> 0
         1 |-> (1,...,1)
                c_i |-> e_(i+1)-e_i
                          e_i |-> 1.

Thus the relative rank recovers the number of equality points, while the connecting map recovers their cyclic incidence. The rank-one closed winding is the sum of all named contact generators, not an individual closing edge. The same calculation applies to the inclusion of the nerves.

## Chain model

The function f is continuous piecewise affine with finitely many affine pieces of nonzero slope (each piece follows one of the finitely many tent branches). Hence the contact set is finite and each contact has at least one side in U: alternatively, every closed danger arc is the closure of its interior, so C is the closure of U. Take disjoint sufficiently small neighborhoods of the contacts, relative to C. The closed complement of their interiors in C is contained in the interior of U relative to C and can be excised. A neighborhood is either a half interval with its endpoint omitted from U, or an interval punctured at the center. The former pair has zero relative homology; the latter gives Z in relative degree one with the indicated signed boundary. The separate relative groups therefore add over the contacts.

If max f=h then C is the circle, all contacts are two-sided, and U is the circle minus those points. The cycle fundamental class crosses each contact once positively, giving the diagonal map. The other maps follow by the oriented endpoints and augmentation. k=1 is allowed: the boundary of its one generator is zero because both sides are in the same open component.

To compare the actual nerve inclusion, shrink all open arcs slightly to closed arcs (use threshold h-epsilon). There are finitely many simplices in the open nerve, so choose epsilon sufficiently small that one selected interior intersection point for each simplex survives; the shrunk closed nerve is then literally N_o. The shrunk union maps to U with a bijection on components and the same H1: nonempty intersections within each open component are preserved, and if U is the whole circle, compactness permits choosing epsilon small enough to preserve whole coverage. Otherwise every component is contractible. Subdivide the circle at the endpoints of the two closed families. The good-cover nerve comparison is natural for this inclusion: it can be computed from the double complex of intersection cellular chains, whose augmented rows resolve the union by the simplex at each cell and whose columns reduce to the nerves because all nonempty intersections are contractible. The two long exact sequences then identify relative groups and their connecting maps as stated. No extension of the Betti-rank argument alone is assumed.

## Check on a literal family

For speeds 1,...,j with j>=4, the maximum is h=1/(j+1), and the equality points are exactly t=a/(j+1) with gcd(a,j+1)=1. Indeed the j+1 circle points 0,t,...,jt have a gap at most 1/(j+1), and equality forces every gap equal; the step must then generate that regular polygon. The relative rank is therefore Euler's totient of j+1 (four for speeds 1,2,3,4). This is a check on the inclusion and makes no claim about classification of all equality rows or exclusion of a strict cover.

## All arithmetic-progression contact levels, not just the maximum

The entire contact ledger for speeds 1,...,j is given by the Farey gaps of order j. If a/b<c/d are consecutive in that sequence, on the open gap one has exactly

    f(t)=min(b t-a, c-d t).

To verify this without assuming the minimizing speed, use bc-ad=1. Every integer vector (u,v) with v>0 is m(a,b)+n(c,d) for integral m,n. For a zero u/v at or to the left of a/b, n<=0 and m>=1; on the gap, v t-u=m(bt-a)-n(c-dt)>=bt-a. For a zero at or to the right of c/d the symmetric inequality gives |vt-u|>=c-dt. All zeros of the indicated speeds lie outside the open Farey gap, so the two endpoint speeds attain the envelope.

It follows that every gap contributes exactly one two-sided contact, at its mediant (a+c)/(b+d) and height 1/(b+d). There are no other two-sided contacts at any positive threshold. Thus at height 1/s the integral relative rank is

    #{b : s-j <= b <= j, gcd(b,s)=1},  j+1<=s<=2j-1,

and zero otherwise. Each allowed ordered coprime pair (b,s-b) gives exactly one Farey gap in [0,1], by the unique solution of bc-ad=1 with 0<=a<b, and the standard neighbor test b+d>j. The number at the top height 1/(j+1) reduces to phi(j+1). At j=4 the rank is four at 1/5, zero at 1/6, and two at 1/7. Below the top height the boundary of each contact joins the two open components it closes; contracting earlier-closed gaps gives the full merge graph, not merely the count of new contacts.
