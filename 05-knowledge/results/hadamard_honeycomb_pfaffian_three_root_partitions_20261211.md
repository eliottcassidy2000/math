# The three-partition Pfaffian law for marked honeycomb forests

This upgrades the one-row circulant rank certificate and the even-width opposite-parity two-root census discussed in the seminar on 2026-12-11. The new statement gives every maximal signed root minor on **any finite abelian two-direction quotient**, and an exact common divisor for the whole ledger. This is a signed statement, not an unsigned enumeration or a new claim about the flip minimum.

## Setup and statement

Let \(G=\langle x,y\rangle\) be finite abelian of order \(N\), with \(0,x,y\) distinct. A star at \(i\in G\) has paired incidence columns \(u_i=e_{i-x}-e_i,\ v_i=e_{i-y}-e_i\). Put \(K=\sum_i(u_iv_i^t-v_iu_i^t)\). Write \(A=G/\langle x\rangle,\ B=G/\langle y\rangle,\ C=G/\langle y-x\rangle\), of orders \(a,b,c\). Set \(k=a+b+c-2\). Form the \(N\)-by-\(k\) integer matrix \(D\) from all \(A\)-class indicators and the \(B,C\)-class indicators except the zero class of each. Let \(H=\mathrm{im}(G\to A\times B\times C)\).

For every \(k\)-set \(R\) of marked sites and \(S=G\setminus R\),
\[
 \left|\operatorname{Pf} K_{S,S}\right|=\frac{N}{abc}\left|\det D_{R,*}\right|.
\]
With compatible orientation conventions, the *signed* formulas also hold up to one global sign and the usual complementary row shuffle sign. Across all \(R\), the gcd of the nonzero Pfaffians is
\[
 \frac{N}{|H|}=\big|\langle x\rangle\cap\langle y\rangle\cap\langle y-x\rangle\big|.
\]
Expansion in whole pairs counts signed rooted forests: every component contains exactly one root and every permitted selection contributes \(+1\) or \(-1\). A failed root test says cancellation in the signed reader, not necessarily absence of such forests.

## Proof

For a character \(\chi\), put \(\alpha=\chi(x),\beta=\chi(y)\). Up to sign or inversion depending on Fourier convention, the eigenvalue is \((\alpha-1)(\beta-1)(\beta-\alpha)/(\alpha\beta)\). The three zero-mode sets are the annihilators of \(\langle x\rangle,\langle y\rangle,\langle y-x\rangle\); each pair meets only in the trivial character since any two step directions generate \(G\). Thus their union has size \(k\), and the columns of \(D\) are a real basis of the kernel. The nonzero absolute eigenvalue product is
\[
 P=\frac{(N/a)^a(N/b)^b(N/c)^c}{(abc)^2}.
\]
For example the product of \(|1-\chi(x)|\) over characters outside its own annihilator is \((N/a)^a\), by the roots-of-unity product. Removing the other two nontrivial annihilators divides by \(b c\): evaluation on \(x\) gives all characters of the cyclic quotients \(B,C\) once. The other two factors give the cyclic permutations of this calculation.

All classes have uniform sizes, and every two-class intersection has uniform size because all pair projections are surjective. After projecting the \(B,C\) columns off the constant vector they are mutually orthogonal and orthogonal to the \(A\) column space. Their Gram determinants are \((N/b)^{b-1}/b\) and \((N/c)^{c-1}/c\), from the corresponding centered matrices \( (N/b)(I-\mathbf1\mathbf1^t/b)\) and \( (N/c)(I-\mathbf1\mathbf1^t/c)\) on the retained columns. These formulas include the empty-block cases. Therefore
\[
 \det(D^tD)=\frac{(N/a)^a(N/b)^b(N/c)^c}{N^2}.
\]
Choose orthonormal frames on image and kernel of \(K\). The determinant of \(K_{S,S}\) is \(P\) times the squared maximal image-frame minor on \(S\). Complementary minors of the full orthogonal frame identify that square with \(\det(D_{R,*})^2/\det(D^tD)\). Taking the nonnegative square roots proves the formula. The oriented version also follows by taking the top exterior power of the image two-form. An incidence minor in the pair expansion is zero unless it describes a forest with one marked root per component (cycle, unrooted component, or both cause rank failure). In the permitted case reorder by components and eliminate leaves to obtain magnitude one.

For the content, set \(Q=(A\times B\times C)/H\). Each coordinate map to \(Q\) is onto, since the projection of \(H\) onto the other two factors is onto. Take a vector in the kernel of the indicator map over \(\mathbb Q/\mathbb Z\); it is three functions \(f,g,h\) whose sum is zero on \(H\), with \(g(0)=h(0)=0\), hence \(f(0)=0\). Each function factors through its coordinate map to \(Q\): two arguments with the same image differ by an axis element of \(H\), so holding the other two coordinates fixed forces the same value. The descended functions satisfy \(f(u)+g(v)+h(-u-v)=0\) for all \(u,v\in Q\). Setting either argument to zero, then varying both, shows that all are the same homomorphism \(Q\to\mathbb Q/\mathbb Z\). Conversely every such homomorphism works. The kernel thus has order \(|Q|\), which by Smith normal form is the content of the maximal minors of \(D\). Multiplying by \(N/(abc)\) proves the stated gcd.

## Two readable charts

* **Cyclic one-row chart.** For \(G=\mathbb Z/N,\ x=1,\ y=s\), put \(b=\gcd(N,s)\), \(c=\gcd(N,s-1)\). Each marked site \(r\) is an edge \((r\bmod b,r\bmod c)\) in a \(K_{b,c}\) with \(N/(bc)\) copies of each edge. The maximal root minor survives exactly when these edges form a spanning tree, and then the signed magnitude is \(N/(bc)\). To see the tree condition, replace the constant column by the missing \(B\) indicator using \(\mathbf1=\sum B_j\); the resulting matrix is a one-column-deleted incidence matrix after changing the signs of its \(C\) columns. This simultaneously explains the single-root, even opposite-parity, and arbitrary composite multi-root cases. By ordinary matrix-tree counting, exactly \(b^{c-1}c^{b-1}(N/(bc))^{b+c-1}\) root sets survive.
* **A genuinely three-direction chart.** For \(G=C_2^2\), the three quotients give the four parity-even triples \(000,011,101,110\). Their indicator minor has determinant of magnitude \(2\), not \(1\); \(N/(abc)=1/2\), so the actual Pfaffian magnitude is \(1\). More generally if \(a=b=c=2\), the same four root types occur and the census survives precisely for one of each type, with magnitude \(N/4\). Here the three partitions really are needed, though any two detect all four types in this particular chart.

The physical object behind the Fourier zero modes is therefore a **marked partition determinant**: which local residue classes each root links, not just how many roots there are. In the two-partition chart this is an ordinary tree; the fully three-direction chart adds the integral content of the linked class table.
