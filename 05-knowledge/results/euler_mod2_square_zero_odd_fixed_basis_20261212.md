# In odd dimension, square-zero graph-square targets have no extra labeled obstruction

Work over F2 in the given vertex basis. If G is symmetric, G²=0, and n is **odd**, then it has a symmetric zero-diagonal square root in that basis exactly when

    n - 2 rank(G) >= rank(G) mod 4.

This is precisely the known Jordan similarity test in this stratum, even when the diagonal of G is nonzero. The fixed-basis proof differs from the alternating-target result: the marked vector must lie in the **kernel** of a symplectic root, not in its image.

## Remove the characteristic line and correct the diagonal

Let c be the all-ones vector and d=diag(G), viewed as a column. Since G²=0, Gc=0 (read diag G²). Also Gd=0: self-adjointness and the alternating/nonalternating characteristic identity give B(d,Gx)=B(Gx,G(Gx))=0. The characteristic vector c has norm one in odd dimension, so W=c^perp is symplectic; d belongs to W because tr(G)=0. Write T=G|W.

A symmetric zero-diagonal root must satisfy Ac=d, since diag(A²)=A c. Its form on W is A w=S w+B(d,w)c for a self-adjoint alternating operator S on W. Conversely these formulas always make A symmetric and zero-diagonal. Squaring them gives exactly

    S²=U := T + d d*,     S d=0,

where d*(x)=B(d,x). The operator U is alternating and square-zero: its added term cancels the diagonal, and Td=0, d*d=0. In particular d lies in ker U. This converts the prescribed-basis problem to a square-zero symplectic target with one kernel mark.

## The marked symplectic test

Write I=im U, r=dim I, k=dim W-2r. As in [the alternating-target proof](hadamard_mod2_square_zero_fixed_basis_mark_20261212.md), a symplectic alternating root S is obtained by pairing equal Jordan chains of lengths at most four, and its even multiplicities m_j satisfy

    r=m_3+2m_4,     k=m_1+2m_2+m_3.

Every alternating square-zero U of rank r has this same symplectic normal form. If d=0 there is no mark, and feasibility is k>=r mod 4. If d is nonzero in I, every feasible list has ker S intersecting I nontrivially: at least one chain of length three or four contributes its bottom. The stabilizer of U is transitive on I minus zero, since it contains the symplectic group of the nondegenerate alternating form induced by U on an isotropic dual to I. Thus a suitable S can kill d.

If d is outside I, a kernel vector outside I is available exactly when m_1 or m_2 is positive; chains of lengths three and four have their bottom inside I. The stabilizer is transitive on ker U minus I (the symplectic action on the complement and the two-transvection shear in the linked proof). So here the marked test is k>=(r mod 4)+2: necessity follows from the chain equations, and for sufficiency take m_3=r mod 4 and use at least two length-one chains.

## Eliminate the marked coordinates from the existence criterion

Put rho=rank T=rank G. If d lies in I then rho=r. Indeed on a dual to I, U is a nonsingular alternating form; the determinant lemma for the rank-one perturbation has correction zero because its inverse is alternating. This includes d=0. If d is outside I then rho=r+1: d* is nonzero on ker U=(im U)^perp, and the old and added image directions are independent. In the first case n-2rho=k+1, an odd number, and the test is k>=r mod 4. In the second n-2rho=k-1 and rho mod 4=(r mod 4)+1, which is exactly the marked test above. Either way the displayed rank condition is equivalent.

After constructing S by the chain list and a symplectic transport carrying its kernel mark to d, the initial formulas produce the actual graph adjacency. No modification of G or of its vertex labels is required. Even dimensions need separate marked tests; for example the even all-ones rank-one obstruction and the six-label alternating examples still apply.
