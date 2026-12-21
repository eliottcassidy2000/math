# Maximal Jordan clocks commute in disjoint packets

Take an odd prime p, d=p+1, R=Z/p^r with r>=1, and G=GL_d(R). A **clock** is an element of order p^(r+1). Write its **receipt** as the nonzero rank-one square-zero matrix A over F_p defined by g^(p^r)=I+p^(r-1)A. The [top-power calculation](./lagrange-automorphism-tower-jordan-clock-power-receipt-and-solvable-sections.md) proves that clocks are exactly the lifts of regular unipotents modulo p, and A is the p-th power of the reduced nilpotent part.

## Commuting packets and their exact size

The commutation graph on clocks is a disjoint union of equally sized complete graphs, each with
$
 (p-1)p^{rd-2}
$
vertices. The clocks of a packet all have receipts on one projective line, and each of the p-1 nonzero scalar receipts on that line occurs equally often.

To prove this, fix a clock g. A cyclic vector for its regular unipotent reduction lifts to a cyclic vector over R: the determinant of the d-vector orbit basis is a unit because it is nonzero modulo p. Every commuting endomorphism is uniquely a polynomial in g, determined by its value at the cyclic vector. Thus the group centralizer is the unit group of the commutative rank-d algebra R[g]. Its reduction is F_p[J], where J is a single nilpotent Jordan block. If a second clock h lies there, then its reduction also generates F_p[J], since a regular nilpotent polynomial in J must have nonzero linear coefficient. Consequently the d powers of h span R[g] modulo p and their coefficient determinant is a unit. It follows that R[h]=R[g], and the group centralizers coincide. This proves the disjoint-clique assertion, including transitivity of commutation on this particular set.

A p-element in the centralizer is exactly a polynomial whose constant term in the reduced J-basis is 1. The constant term is the only prime-to-p quotient here; its kernel is a p-group. There are p^(rd-1) such polynomials. To have maximal order the reduced linear coefficient c must be nonzero. The top power is I+p^(r-1)cJ^p, by the receipt formula and Frobenius in F_p[J]. Each c determines exactly p^(rd-2) clocks, giving the claimed count and equal multiplicity. Directly replayed the truncated-polynomial formula on 5,339 p-elements at (p,r)=(3,1),(3,2),(5,1), of which 18, 1458 and 2500 respectively were clocks.

For an exact census, divide the [total clock count](./lagrange-automorphism-tower-jordan-clock-power-receipt-and-solvable-sections.md) by the packet size. At p=3 and r=1 the total is 449,280, partitioned into 24,960 packets of 18. The conjugacy action is transitive on the 520 projective receipt lines, so each line supports 48 separate packets. In particular a common receipt does not force commutation.

## The abelian shadow overstates simultaneous compatibility

Two prescribed exact receipts admit some commuting clock representatives if and only if they are nonzero scalar multiples. Necessity follows from the packet theorem; for sufficiency, powers of one clock realize every nonzero multiple. Every nonzero rank-one square-zero receipt is attainable, by conjugating the standard block.

Fix a nonzero column u. The square-zero subspace $\{u\phi:\phi(u)=0\}$ has dimension d-1, so all its nonzero receipts commute as group top powers: the matrix products of any two are zero even at r=1. Yet a commuting set of clocks above this subspace sees at most one projective line and at most p-1 distinct nonzero receipts. A choice of one clock per line gives $(p^{d-1}-1)/(p-1)$ pairwise noncommuting clocks with pairwise commuting top powers. For p=3 that is 13 mutually incompatible full clocks above a commuting receipt bank.

This is a group version of the [joint tournament move-square distinction](../05-knowledge/results/chanpak_joint_move_squares_20261201/README.md): compatibility of projected marks does not certify compatibility of the named operations. It also puts an exact constraint on a Ferrers/shear selector: reading several independent top directions inside one abelian register does not supply simultaneous commuting lifts of their high-order clocks. The theorem does not construct the next intrinsic Aut gate.
