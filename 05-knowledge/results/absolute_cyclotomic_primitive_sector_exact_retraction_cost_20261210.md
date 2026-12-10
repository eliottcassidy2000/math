# The primitive-conductor sector has an exact linear and determinant cost

In [Shannon's one-coordinate Čech retract](https://github.com/eliottcassidy2000/math/commit/51c4c1fb2a90d0c215039f391537b088f51dd1ac), the common comparison is a cyclic polynomial quotient. Before the common scaling it uses a squarefree working conductor \(D=\prod p_i\) and a polynomial \(f\) that is an lcm of binomials \(X^n-1\), with \(D\nmid n\) for every index. The full cyclic module preserves a primitive vector. What happens if one keeps only the primitive-conductor roots?

Let \(O=\mathbb Z[\zeta_D]\), \(y=f(\zeta_D)\), and define the active neighbors
\[
P=\{p\mid D:\ \Phi_{D/p}\mid f\}.
\]
Assume \(D\ge2\). Then:

* In the localization of \(O\) at any prime over \(p\in P\), \(y\) has uniformizer valuation exactly one. At every other finite prime, \(y\) is a unit.
* The index of multiplication by \(y\) on \(O\) is exactly \(\prod_{p\in P}p^{\varphi(D/p)}\). Its cokernel as an abelian group is \(\bigoplus_{p\in P}(\mathbb Z/p)^{\varphi(D/p)}\).
* The marked vector \(y\) is primitive as an element of the free abelian group \(O\) exactly when \(2\notin P\). If \(2\in P\), its content is exactly 2. Thus every *odd* active neighbor carries an integral determinant cost without obstructing a linear marked retraction. The only obstruction in this primitive sector to an integral linear retraction is a missing dyadic neighbor.

## Proof

The lcm \(f\) is a product of distinct cyclotomic factors, all at indices \(m\) with \(D\nmid m\). At residue characteristic \(p\), a factor can meet \(\zeta_D\) only when the \(p\)-free parts of \(m\) and \(D\) coincide, since reduction retains the exact prime-to-\(p\) order of a root of unity. When \(p\nmid D\) such \(m\) are all multiples of \(D\), hence unavailable. When \(p\mid D\) and \(D\) is squarefree, the only allowed such index is \(m=D/p\). In particular all other factors are local units.

For this single possible nonunit factor put \(m=D/p\). Write \(\zeta_D=\alpha\beta\), with \(\alpha\) primitive of order \(m\) and \(\beta\) primitive of order \(p\); both lie in \(O\). The number \(\beta-1\) is a uniformizer at \(p\) because \(\Phi_p(1+X)\) is Eisenstein and the prime-to-\(p\) cyclotomic factor is unramified there. Among the roots of \(\Phi_m\) only \(\alpha\) reduces to the reduction of \(\zeta_D\); the roots have distinct residues. Therefore \(\Phi_m(\zeta_D)\) is \(\alpha(\beta-1)\) times a local unit, exactly one step.

The quotient at each such prime is its residue field, so it is killed by \(p\). The total residue dimension at \(p\) is \(\varphi(m)\), the sum of the residue degrees of the prime-to-\(p\) cyclotomic component (equivalently the ramification index in \(O\) is \(p-1\) at every prime over \(p\)). This gives the claimed cokernel and determinant. It also shows that division of \(y\) by the rational integer \(p\) is integral only when the valuation 1 is at least \(p-1\), namely at \(p=2\); \(y/4\) is not integral. A vector in a finite free abelian group admits a linear functional sending it to 1 precisely when its integer content is one.

## Application to the Čech comparison

Compose the common quotient in the finite marked grid with \(w\mapsto\zeta_{DM}\). This keeps exactly its primitive \(DM\)-sector. The image of the common marked vector is \(f(\zeta_{DM}^M)\), with \(\zeta_{DM}^M\) primitive of order \(D\). The larger cyclotomic ring is integral over \(O\); a rational quotient \(y/m\) lies in it only if already integral in \(O\) (intersect with \(\mathbb Q(\zeta_D)\)). Thus the content is unchanged after this common scaling. If \(2\notin P\), choose an integral linear functional on the primitive \(DM\)-sector taking the mark to 1 and pull it back in every face just as in the full cyclic quotient. It is compatible with all specified arrows, since they all reach the same common sector. If \(2\in P\), **no** linear functional through only that primitive sector normalizes the mark integrally. The full cyclic quotient still does; it retains lower-order components.

For example \(D=6\) and \(f=\operatorname{lcm}(X^2-1,X^3-1)\) give both neighbors. Multiplication has index \(2^2\cdot3=12\) on \(\mathbb Z[\zeta_6]\), but the linear obstruction is exactly 2, not 12. If only the odd neighbor survives, the primitive sector still linearizes integrally although the multiplication map has nonunit determinant.

This is a strict finite comparison test and an exact cost for throwing away part of the cyclotomic comparison module, not a statement about absolute shtukas or a bound for the proper chart outside its marked sectors.
