# One arithmetic place sees the paired Petersen defect: 17, not 3

December 11, 2026. The [eleven-mark Petersen–dodecahedron trade](riemann_platonic_pentagon_petersen_frobenius_brauer_trade_20261211.md) has identical cyclic Frobenius data. Its simultaneous \(D_3\) test is not just an abstract subgroup witness. In the specific \(A_5\) field used there, it is the **actual decomposition group at 17**. The two étale algebras are locally isomorphic at every other place, including 2 and 3. This locates a failure of étale comparison at a base place; it is separate from the [coefficient-prime 3 integral lattice obstruction](https://github.com/eliottcassidy2000/math/commit/466d25f7fca7b5d118ef738a6f51b4d38aebaecd).

Use the [quintic field](https://www.lmfdb.org/NumberField/5.1.18496.1) with \(f=x^5-x^4+2x^2-2x+2\), its splitting field, and \(X=1+\text{duads}\), \(Y=\text{cubes}+\text{axes}\). Let \(K_X,K_Y\) denote the étale algebras corresponding to those sets (products of stabilizer fixed fields). At a place, they are determined by the orbits of its decomposition group \(D\); inertia orbits within an orbit record the ramification index. We use the usual [local-field decomposition and inertia rules](https://math.berkeley.edu/~apaulin/NumberTheoryNotes.pdf).

## The triangular decomposition group at 17

The squarefree-factor Hensel split and the first shifted constant are explicit:
\[
 f\bmod17=(x-15)^3(x^2+10x+13),\qquad
 f(15)=709172=17\cdot41716,\quad 17\nmid41716.
\]
The quadratic has nonsquare discriminant \(14\bmod17\). The cubic factor shifted by 15 is Eisenstein: its lower coefficients are divisible by 17 and its constant has valuation one, since the coprime quadratic factor is a unit at 15. The local root orbits on the five cubes are therefore \(3+2\), with the triple totally ramified and the duad unramified quadratic. The decomposition group is contained in the triangle–duad stabilizer \(D_3\simeq S_3\). Its order is divisible by three (ramification) and two (residue extension), so it is exactly that stabilizer. Inertia is \(C_3\): it fixes the unramified duad pointwise and is transitive on the triple.

Write \(U/\mathbb Q_{17}\) for the unramified quadratic and \(E=\mathbb Q_{17}(\sqrt[3]{17})\). Every totally ramified cubic over \(\mathbb Q_{17}\) is isomorphic to \(E\) in this case: for a uniformizer \(\pi\), the element \(\pi^3/17\) is a unit, and cubing is bijective on units because it is bijective on \(\mathbb F_{17}^{\times}\) and lifts by the simple-root form of Hensel. The local splitting field is \(EU\). The residue field of \(U\) contains the primitive cube roots, which lift to \(U\). Let \(\sigma\) send \(\sqrt[3]{17}\) to \(\zeta_3\sqrt[3]{17}\), and choose the Frobenius lift \(\tau\) fixing \(\sqrt[3]{17}\); its action on \(\zeta_3\) is exponent 17, namely inversion. Thus \(\tau\sigma\tau^{-1}=\sigma^{-1}\). Here the noncommuting marks are actual inertia and a Frobenius lift in one local group, not formal matrices over different crystalline fields.

The rotation subgroup \(C_3\) fixes no axis. Its two size-three axis orbits cannot be exchanged by the involution in this \(S_3\): an axis stabilizer \(D_5\) meets \(S_3\) in order at most two, and the six axes contain no orbit of size six. For this last assertion, an involution of \(S_3\) fixes two axes; since \(C_3\) acts freely, a fixed axis already gives an orbit of size three and forces the remaining three also to be an orbit. On duads, separate those within the triangle, those meeting both parts, and the given complementary duad. This gives the full table:
\[
\begin{array}{c|c|l}
\text{marks}&(e,f)\text{ of each orbit}&\text{local algebra factor(s)}\\ \hline
1&(1,1)&\mathbb Q_{17}\\
\text{duads}&(3,1),(3,2),(1,1)&E,\ EU,\ \mathbb Q_{17}\\
\text{cubes}&(3,1),(1,2)&E,\ U\\
\text{axes}&(3,1),(3,1)&E,\ E.
\end{array}
\]
Here \(f\) in the table denotes residue degree. Hence
\[
 K_X\otimes\mathbb Q_{17}\simeq \mathbb Q_{17}^{\,2}\times E\times EU,\qquad
 K_Y\otimes\mathbb Q_{17}\simeq U\times E^{\,3}.
\]
Both residue-degree lists are \(1,1,1,2\), so the local zeta factors still coincide. Both discriminant exponents are six: tame degree-three ramification of residue degree one costs two, and of residue degree two costs four. The decompositions nonetheless differ, visibly in the two rational local factors on the first side and none on the second. Those rational factors are the extra mark and the unique complementary Petersen vertex of the triangle. Thus this is the actual local realization of the triangular reflection test, not a count obtained by dropping the ramification mark.

## Why every other place agrees, including the wild prime

At 2 the reduction \(x^4(x-1)\) gives one rational local root and one Eisenstein degree-four factor. The quartic is Eisenstein because the constant \(f(0)=2\) has valuation one and the lifted linear factor has unit constant. The local decomposition group is therefore contained in the point stabilizer \(A_4\). It is exactly \(A_4\), as can be checked independently from the six-axis resolvent \(b=x^6+6x^4-56x^2-136x+8\). Its Newton polygon is a single segment of slope \(-1/2\). For any root \(\alpha\), dividing the equation by 8 shows that \(\alpha^2/2\) reduces to a root of \(z^3+z^2+1\) over \(\mathbb F_2\), which is irreducible. The local degree of \(\alpha\) is therefore at least six (ramification divisible by two and residue degree divisible by three). The group has order divisible by six and divides twelve; index two in \(A_4\) is impossible, since \(A_4\) is generated by elements of order three. Thus the group is \(A_4\), not just \(V_4\). In this group the degree-six orbit on duads inside the moving four and the degree-six axis orbit are both \(A_4/C_2\) (there is just one conjugacy class of involutions). The degree-four duad orbit consisting of those through the fixed cube matches the four moving cubes, and the remaining two trivial marks match as well. So the étale algebras at 2 are isomorphic even before forgetting inertia.

At unramified places the decomposition groups are cyclic; the original cycle-type equality gives isomorphic restricted sets. The only ramified rational primes are 2 and 17 because the discriminant of \(f\) is \(136^2\). The real place also has a cyclic decomposition group of order at most two. Consequently 17 is the **unique** failed local étale comparison. The integral comparison can fail at coefficient prime 3 despite the base-prime-3 étale packets being isomorphic; it compares a global lattice, not the restriction to the cyclic decomposition group at 3.

The geometric and arithmetic realizations now give two concrete tests for the level-11 comparison: preserving cyclic data alone is weaker than preserving a common-group action, and preserving the local Euler factor and the discriminant exponent together still loses the action of a Frobenius lift on inertia. These finite étale tests do not identify the level-11 Hodge line with its Frobenius image or construct an absolute shtuka.
