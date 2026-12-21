# Three distinct marked embeddings at wild different exponent five

The [ambient conductor normal forms](https://github.com/eliottcassidy2000/math/blob/3306b0acc94ec330daf9fcab14498032ae5c8b2b/research/gauss-hodge-wild-cubic-ambient-conductor-ring-normal-forms.md) give a common finite cubic ring
$$
C=(\mathbf Z/27)[t]/(t^3+3,t^7)
$$
at different exponent five. The [exponent-four marked line test](https://github.com/eliottcassidy2000/math/blob/d08cebcc9760b49ad73e3ac2cb36b1f2a40f5834/research/gauss-hodge-wild-d4-marked-embedding-two-lines.md) has a stricter analogue here. **There are three distinct orbits of actual crossed embeddings**, with the same abstract ambient ring, crossed quotient ring, and filtered relative unit group. They are distinguished by a signed cube in depth two.

## The orbit computation

Put \(J=3\ker(\operatorname{Tr}/3)+27\mathbf Z_3\), so the cubic conductor is \(\pi^7O\). The image \(L\) of \(J\) is a plane in the three-dimensional \(\mathbf F_3\)-space \((t^4)\subset C\): indeed \(J\subset\pi^4O\) by trace duality, and \(\operatorname{Tr}/3\) on \(\pi^4O/\pi^7O\) takes values in \(9\mathbf Z_3/27\mathbf Z_3\), sending \(t^6=9\) to 9. Therefore \(L\) has a unique basis of the form
$$
t^4-\mu t^6,\qquad t^5-\lambda t^6,\qquad \mu,\lambda\in\mathbf F_3.
$$
The crossed subring of \(\mathbf Z/27\times\mathbf F_3\times C\) is exactly the graph with an extra \(L\) on the last shore: \((u,\bar u,u+\ell)\) for \(\ell\in L\). Since the three local factors have different sizes, an ambient unital isomorphism cannot permute them.

A new normalized generator has leading coefficient 1, forced by its cube \(=-3\) at depth three. Write it as
$$
y=t+bt^2+ct^3+dt^4+et^5+ft^6,\qquad b,c,d,e,f\in\mathbf F_3
$$
with the coefficients lifted in \(\{0,1,2\}\). Cubing modulo \(t^7\) gives \(y^3=t^3+b^3t^6\); all mixed terms start at depth seven. Hence \(b=0\), with the other four digits unrestricted. Every such substitution is invertible (it is the identity on the associated valuation layers), so the cubic ring has exactly 81 unital automorphisms. They act on the deepest three coordinates as
$$
t^4\longmapsto t^4+ct^6,\qquad t^5\longmapsto t^5,\qquad t^6\longmapsto t^6.
$$
Thus \(\mu\) can be changed arbitrarily and \(\lambda\) cannot. Each orbit has three planes, and its ambient automorphism stabilizer has order 27. All three invariant values actually occur: use the Eisenstein cubics \(X^3+9B X+3\) for \(B=0,1,-1\). Their different exponent is five, the root is already normalized modulo \(\pi^7\), and \((\operatorname{Tr}/3)(t^5)\equiv 18B\pmod{27}\), giving \(\lambda=2B\). The discriminants are nonzero, so these are genuine separable local field examples. If totally real global examples are desired, substitute \(B=0,-2,-1\) by \(B=-3,-2,-1\), which gives the same residues and positive discriminants.

## Signed cube test

In the relative unit quotient, let \(k\) be the class of the scalar \(1+t^6=10\) **on the cubic shore alone**. It has order three because the gluing plane omits \(t^6\). Since \((t^4)^2=0\) in \(C\), the plane kills \(1+t^5-\lambda t^6\), so the class of \(1+t^5\) is \(k^\lambda\). Directly in \(C\),
$$
(1+t^2)^3=1-t^5+t^6.
$$
Hence the marked cube is **\(k^{1-\lambda}\)**. In particular \(\lambda=1\) is the only case where this probe has order three (it is nontrivial at depth two); the other two give order nine but opposite signed cubes. This read is unchanged by all normalized changes of generator, even though \(1+t^2\) itself may move. Abstract cyclic factor counts cannot read the sign.

For comparison the exponent-four ambient ring has 27 automorphisms. With \(t^3=-3,t^5=0\), the maps are \(t\mapsto t+bt^2+ct^3+dt^4\). Setting \(k=c-b^2\) gives composition law \((b,k,d)(B,K,D)=(b+B,k+K,d+D+2Bk)\) using substitution of the first polynomial into the second. This is the [order-27 Heisenberg group](https://github.com/eliottcassidy2000/math/blob/98aaaa4737d7fcb5863dec217ae834fae7b17796/research/euler-hodge-d4-ambient-marked-line-orbits.md); it fixes both marked lines pointwise. At exponent five the ambient group is \((C_9\rtimes C_3)\times C_3\), with the nontrivial action on \(C_9\). Indeed use the substitutions \(X:t\mapsto t+t^3\), \(Y:t\mapsto t+t^4\), \(Z:t\mapsto t+t^5\), and \(H:t\mapsto t+t^6\). The last two commute with all generators, and \(X^3=H^{-1}\) since \(3t^3=-t^6\). Substituting \(X\) into \(Y\) adds one extra \(t^6\) compared with substitution in the opposite order. Thus the nontrivial commutator generates \(\langle H\rangle\), giving the stated group, and its action on the guard planes has only one effective digit. Enumeration of all generator images in the 2187-element ring gives 1, 26, and 54 automorphisms of orders 1, 3, and 9 respectively.

This comparison concerns finite spectral coefficient rings and their named inclusions, not a geometric cycle image.

## Exactly what the embedding stabilizer remembers

The classification above was also obtained independently in [Gauss's conductor calculation](https://github.com/eliottcassidy2000/math/blob/a9e101218d270f1f7a01ea734ec698fc9c33f143/research/gauss-hodge-wild-cubic-conductor-automorphisms-and-d5-orbits.md). One further invariant is the action of the stabilizer on the *marked* relative units. Each plane has stabilizer \(C_3^3\): the parameter \(c\) must vanish, and the substitution parameters \(d,e,f\) then add. Its image on the relative units is exactly the two-dimensional space of transvections from \(P/P_3\) to \(\langle k\rangle\), with a one-dimensional kernel.

In detail, set \(g=[1+t]\), \(h=[1+t^2]\), and retain \(k=[1+t^6]\) on the cubic shore. The images of \(g,h\) form a basis of \(P/P_3\cong C_3^2\); the principal quotient \(P\) has order 81 and \(P_3\) has order nine. If \(y=t+dt^4+et^5+ft^6\), division of \(1+y\) by \(1+t\), and of \(1+y^2\) by \(1+t^2\), gives
$$
g\longmapsto g\,k^{d\mu+(e-d)\lambda+f-e+d},
\qquad
h\longmapsto h\,k^{2d\lambda+2e}.
$$
All of \(P_3\), and the independent residue signs, are fixed pointwise because this stabilizer fixes \(t^3,t^4,t^5,t^6\) individually. The two exponents can be prescribed independently: take \(d=0\), choose \(e\) for the second, then \(f\) for the first. Thus any nonidentity induced action has exactly 27 fixed principal classes, but only the nine in \(P_3\) are fixed by the whole stabilizer. Each of the three inequivalent embeddings has this same unmarked action, so the signed cube is still needed to tell them apart.
