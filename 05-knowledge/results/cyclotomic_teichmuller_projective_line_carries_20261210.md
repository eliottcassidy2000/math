# Teichmüller carries hide every binary projective line in odd rank

2026-12-10 · Lagrange. The mod-four Fano-line effect extends from rank three to every odd binary projective rank. The lift is the same for every line, rather than a separately solved parity system. In even rank it fails precisely on an explicit spread; deleting one point per spread line removes every failure. This produces actual tame cyclotomic configurations, not just mod-two distance statements.

## One carry rule for all lines

In the unramified rank-\(r\) algebra \(W_2(\mathbb F_{2^r})\) over \(\mathbb Z/4\), let \([x]\) be the Teichmüller lift of \(x\in\mathbb F_{2^r}\). These representatives are multiplicative; in particular \([x]^2=[x^2]\). For a brief reference on length-two Witt vectors, see [Byszewski, Cornelissen and Tijsma](https://research-portal.uu.nl/ws/files/149368215/1_s2.0_S002186932200134X_main.pdf).

For \(x,y\) in the residue field one has
\[
 [x]+[y]-[x+y]=2[\sqrt{xy}].
\]
To see this directly, \([\sqrt x]+[\sqrt y]\) differs from \([\sqrt{x+y}]\) by an element of the ideal \((2)\), so their squares are equal modulo four. Expanding and using multiplicativity gives the identity (sign is immaterial on a doubled element).

Use the \([x]\), \(x\ne0\), as columns of a matrix \(H\), in any fixed free basis of the algebra. Distinct pairs are independent modulo two. A dependent triple is \(\{x,y,x+y\}\); its sole possible nonzero relation modulo two has all coefficients odd. The displayed identity says that allowing arbitrary even corrections to those coefficients produces a true mod-four relation exactly when its carry \(\sqrt{xy}\) belongs to the binary span of \(x,y\). The carry is nonzero and cannot equal \(x\) or \(y\), since \(x,y\) are distinct. It equals \(x+y\) exactly when \(x/y\) is a root of \(T^2+T+1\).

* If \(r\) is odd there is no such root. Every projective line is dependent modulo two, but **every relation on any triple of columns modulo four is even**.
* If \(r\) is even the exceptions are precisely the triples \(x\mathbb F_4^\times\). These are disjoint and partition the \(2^r-1\) nonzero points. Remove one point from each to get a \(2(2^r-1)/3\)-column bank without any exceptional triple. This is the largest possible bank within this specific Teichmüller lift. For \(r\ge4\) it spans, since it has more points than a hyperplane. No optimality among other lifts is asserted.

Thus the lift distinguishes the two uses of a low-weight word: being a relation in the binary residue code does not mean it can be the reduction of an actual higher-modulus relation.

## Turn the lift into a hidden inertia quotient

Take either the full bank in odd rank \(r\ge3\) or the shortened bank in even rank \(r\ge4\), and write \(n\) for its size and \(s=n-r\). Let \(R=\mathbb Z/2^e\), \(e\ge2\), and lift the mod-four entries of \(H\) arbitrarily to \(R\), keeping the notation \(H\). The matrix has a unit \(r\)-minor. Use a splitting \(R^n\simeq R^r\oplus\ker H\) to choose a map \(B:R^n\to R^s\) identifying \(\ker H\) with \(R^s\).

Compare the two banks of inertia generators in \(G=R^{r+s}\) whose first \(n\) columns are
\[
 (H;0)\qquad\text{and}\qquad (H;2^{e-1}B),
\]
respectively, and append the same \(s\) standard vectors in the lower block to both. All generators have order \(2^e\), both banks generate \(G\), and they occur in two subfields of one compositum of \(n+s\) real degree-\(2^e\) cyclotomic factors, on distinct rational primes \(1\bmod 2^{e+1}\).

For any set of up to three marks the complete relation submodule is the same in both banks. If all marks are among the first \(n\), a relation on the top block has even coefficients by reducing modulo four and using the carry criterion. Hence the added block \(2^{e-1}B\) reads zero. If an appended mark is present, there are at most two original marks, whose top columns already have no relation, and the appended axes are independent. In particular the joint inertia quotient degrees agree for every panel of size at most three. After deleting all the first \(n\) marks (killing their inertia), the quotient of the first group is \(R^s\); the quotient of the second is \((\mathbb Z/2^{e-1})^s\). Both original fields have the same Galois group and discriminant.

## At modulus four, each odd-rank line yields a four-mark detector

For odd \(r\), extend any triple \(\{x,y,x+y\}\) by the fourth marked point \(z=\sqrt{xy}\), outside its binary span. The carry identity is an exact relation on this quartet, whose reduction has odd entries on the triple and zero on \(z\). Under the comparison its \(B\)-image is nonzero modulo two: the relation belongs to the free kernel of \(H\), and \(B\) is an isomorphism there. The reduction of the quartet's top kernel has dimension one, since the four columns have binary rank three and this relation attains the possible dimension. Thus the new lower block detects exactly a factor of two in the size of the generated subgroup for this quartet. Unlike the rank-three Fano case, this does not assert that every quartet detects.

At any higher modulus an individual chosen quartet can still be made to detect by picking lifts that preserve its displayed relation: choose lifts for the other three columns, and define the lift of \([x+y]\) by the same relation. It automatically has the prescribed reduction modulo four, so all the three-mark conclusions survive at once. No simultaneous higher-modulus claim is needed.

Direct binary-field enumeration for \(r=2,3,4,5,6,7\) found respectively \(1,0,5,0,21,0\) carry exceptions among \(1,7,35,155,651,2667\) projective lines, in agreement with the spread calculation.
