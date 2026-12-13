# Bounded gap forces disjoint three-step routes through high-codegree relays

This extends [the independent-palette Hall budget](https://github.com/eliottcassidy2000/math/commit/86fcffe4ec3b77aed8ef454a5e58f1eea94a0d16)
by using [Gauss's low-codegree endpoint cover](https://github.com/eliottcassidy2000/math/commit/d0e43de4620c889ce7f917c2479e98a921848d73)
as a set to avoid, not as a source of positive moves.
Let G have one triangle per edge and let g be its deficit from
the cap-two maximum at the same order. Use any set S meeting
every old nonedge with codegree 1 or 2 (one can take |S|≤6g).

For any nonadjacent x,i outside S whose common witnesses lie in
a set W, there are at least

    max(0, ceil((d(i)−g−3|W|−5|S|)/3))

internally vertex-disjoint paths x–r–y–i with both internal
vertices outside S, and with y an old nonneighbor of x of
codegree at least three with x. In particular even a pair of
codegree zero must be joined by many such paths if the donor
degree is large at bounded g. One may reverse the roles of
the endpoints and take the larger bound.

## Proof: clear the contested charts, retain actual contacts

Delete the complete old x-triangles incident to a witness in
W or a vertex in S. Their cost is at most 3(|W|+|S|).
The surviving x-link A is disjoint from the i-link, and no
surviving root endpoint belongs to S. Every old i-triangle
is unchanged: a triangle being deleted contains x, and i
is not adjacent to x; all old triangles are edge-disjoint.
Discard from the donor side the link pairs of i that meet S,
at most |S|. At least M=d(i)/2−|S| donor pairs remain
(with zero used if that bound is negative).

Make the bipartite contact graph of retained donor pairs and
surviving root pairs. An actual cross edge witnesses each
contact. For any subset B of retained donors, delete all
root triangles whose pairs belong to N(B), at cost 3|N(B)|,
and then add both x-spokes for every donor in B. Those
spokes have precisely their donor-edge page, since the paying
step removed every cross contact to the remaining root link,
and the i-link is itself an induced matching. Every old
donor edge gets only one extra page. No old surviving edge
is left uncovered. Thus

    2|B| ≤ g+3(|W|+|S|)+3|N(B)|.

Set L=g+3(|W|+|S|). The Hall deficiency is at most
(M_actual+L)/3, where M_actual is the number of retained
donor pairs: for each B, subtract the displayed lower bound
on |N(B)| from |B|. A matching consequently has at least
ceil((2M_actual−L)/3) edges. Choose one physical cross edge
r–y per matched pair of pair-nodes. Their internal endpoints
are distinct and outside S.

Also y was not an old neighbor of x. Otherwise it was a
discarded root-link endpoint, and it could not have an old
edge to the surviving root endpoint r, since the entire old
x-link was a matching and discarded pairs were removed in
full. But x–r–y gives an old common witness. Since neither
x nor y lies in the low-codegree endpoint cover, its old
codegree with x is at least three.

## Separator consequence, without needing the special cover

If deleting a vertex set T separates high-degree vertices x,i,
their common neighbors were all in T. Clear only root pairs
touching T and retain only donor pairs avoiding T. There are
no remaining cross contacts, so the same graft gives

    d(i)−2|N(i)∩T|−3|N(x)∩T| ≤ g.

Thus a nontrivial separator has size at least
(maximal degree of a vertex separated from another surviving
vertex − g)/5. In particular it cannot disconnect a
minimum-degree-δ host into two nonempty components using
fewer than (δ−g)/5 vertices. This is a same-order recycling
bound, not a solution of the adjacent-cap limit.
