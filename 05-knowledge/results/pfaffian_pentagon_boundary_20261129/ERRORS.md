# How many arc reversals can the signed matching terms locate?

**PROVED.** At six vertices the observations before and after a reversal determine exactly which arcs changed whenever at most two changed. Among the observations whose smallest explanation uses three arcs, exactly 100 admit two smallest explanations. Choosing a root identifies these 100 ambiguities, equivariantly, with the ordered pairs of vertices of the Petersen graph. At the opposite extreme the six observations requiring six reversals carry the exceptional action of the symmetric group on six letters.

## Distance in every even order

Keep the labeled signed Pfaffian terms of a tournament. A report is the list of signs that changed between two tournaments. Reports add by symmetric difference and their distance from zero is the least number of arc reversals producing them. For \(n=2m\ge4\), the [matching kernel](DECODING.md) consists of the binary masks \(x_{ij}=s_i+s_j+c\), with \(\sum_i s_i+mc=0\). Thus its nonzero minimum weight is
\[
              d=\min\{2(n-2),\,m(m-1)\}.
\]
For \(c=0\) a nonzero mask is a cut of even shore size \(k\), with weight \(k(n-k)\), minimized at \(k=2\) up to complementation. For \(c=1\) it is the complement of a cut with \(k\equiv m\bmod2\); its weight is \(\binom{k}{2}+\binom{n-k}{2}\), minimized at \(k=m\). Any two explanations with at most \(t\) changes differ in at most \(2t\) places. Hence all such changes can be located uniquely exactly when \(2t<d\). For sharpness, split a minimum-weight kernel mask into two parts as equal as possible. This recovers ordinary tournament arcs from *differences* of signed lists. It needs neither the original orientation nor a Hamiltonian path.

## The first ambiguities at six sites

Here \(d=6\); the ten minimum masks each consist of two disjoint triangles, the two blocks of an unordered \(3+3\) partition. All \(\binom{15}{2}=105\) double reversals give different reports. An ambiguity on three arcs must be a split of one of the ten masks into complementary triples of edges. A triple of edges contained in any such mask determines its partition uniquely. Either it is a whole triangle, or two adjacent edges fill out the vertex set of one block while the third edge lies in the other. There are \(\binom63/2=10\) complementary splits per partition. Exactly **100** reports have two minimum explanations. The other \(455-200=255\) three-arc sets have only one each. This proves the distance-three layer has 355 reports.

Choose a root \(0\). For a given ambiguity let \(A\) be the block containing the root, \(u=A\setminus\{0\}\), and \(B\) its three-element complement. The duad \(u\) is a vertex of \(KG(5,2)\), the Petersen graph. Define a second duad \(v\) as follows.

* For the ambiguity between the two whole triangles, put \(v=u\).
* Otherwise take the unique explanation containing one edge \(x\) of \(A\) and two edges of \(B\). Write \(y\) for the omitted edge of \(B\). If \(x=u\), put \(v=y\).
* If \(x=\{0,a\}\), put \(v=\{a,b\}\) for the unique \(b\in B\setminus y\).

The three cases are detected from \(v=u\), \(u\cap v=\varnothing\), or \(|u\cap v|=1\), respectively, and each recovers the split. All steps commute with permutations of the five leaf labels. Thus there is a canonical meaning of \(100=10^2\) relative to the root.

## What the arithmetic identity preserves

Let \(X\) be the 105 double-reversal reports, \(Y\) the 100 ambiguous three-reversal reports and \(Z\) the entire 1,024-element binary space of reports. Then
\[
                   |X|^2-|Y|^2-1=|Z|=2^{10}.
\]
The arithmetic has a precise symmetry boundary. Under rotation of the five leaf labels, \(X\) and \(Y\) have no fixed elements. The fifteen arcs rotate in three free orbits, and a rotating five-set has no fixed duads. But \(Z\) has **four** fixed elements. The fixed part of the fifteen-dimensional arc space has dimension three. Its map onto the invariant part of \(Z\) is surjective, because the sum of a representative over all five rotates still represents its fixed class in characteristic two. The fixed part of the kernel has dimension one: at order six take \(c=\sum s_i\), normalize the root spin to zero, and the five leaf spins must all agree. The quotient has fixed dimension two.

In particular there is **no** rotation-equivariant bijection \(X^2\cong Y^2\sqcup\{\ast\}\sqcup Z\): the two fixed-point counts are zero and five. There is an exact repair as a set with an action of the cyclic group of order five. On the right replace its five fixed points by one rotating pentagon. Now both sides have only free orbits and the same size, so an equivariant bijection exists after choosing an orbit correspondence. A separate direct path interpretation realizes \(105^2-100^2=1025\) by [one reversal on twelve vertices](BOUNDARY.md).

## The six most distant reports

**FINITE-EXACT.** In the universe of all \(2^{15}\) labeled reversal masks, quotient by the 32-element kernel. The layer sizes in increasing distance are

| Least reversals | 0 | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Reports | 1 | 15 | 105 | 355 | 400 | 142 | 6 |

**PROVED identification.** The unchanged terms of the six distance-six reports are exactly the six one-factorizations of \(K_6\), each a set of five matchings partitioning all fifteen arcs. A realizing six-edge mask consists of the three internal edges of a triple \(A\), together with a perfect matching \(f\) joining \(A\) to its complement \(B\). A perfect matching of \(K_6\) has either one or three cross edges. In the first case it meets the mask evenly exactly when its cross edge belongs to \(f\). In the second it meets the mask evenly when its cross matching is a derangement of \(f\). Thus just five terms stay unchanged, three of the first kind and two of the second, and they partition \(K_6\).

Conversely fix any one-factorization and any triple \(A\). The six internal edges of \(A,B\) are paired across exactly three factors, each using one internal edge on each side. Their three cross edges form a perfect matching \(f\): on each side the three exposed vertices are distinct. The other two factors are the two derangements. This recovers one six-edge realization for every choice of \(A\), hence twenty per factorization. There are \(\binom63\,3!=120\) different such masks (the degree-three vertices identify \(A\)). They yield exactly six factorizations. Each arc occurs in two of the ten terms outside the factorization, all of which must be toggled at least once. Five changes would be necessary just to touch them all, and the total number of changes must be even by summing over the five unchanged terms partitioning the edges. Six is minimal.

The other twelve masks realizing the same report are complements of pentagons. To see this, fix a root. A factorization gives a Petersen perfect matching because its five terms cover the ten leaf duads once. Its complement consists of two pentagons (the orbit of the standard outer and inner pentagons in \(G(5,2)\); equivalently use the six Petersen perfect matchings). A mask complementary in \(K_6\) to either leaf pentagon leaves a term unchanged exactly when it uses one leaf duad from that pentagon. These are precisely the five Petersen matching edges. The six root choices give twelve different masks of weight ten, exhausting the 32 possibilities along with the twenty minimum ones.

The permutations of the six original sites act on these six most distant reports. The action is transitive by relabeling the masks above. An original transposition fixes no factorization: each edge between two of the four fixed sites would have to belong to a fixed matching, and every fixed matching must contain the transposed pair. At most one factor can do so, and it covers only two of the six edges between fixed sites. A transposition therefore acts by **three disjoint transpositions** on the distant reports. The kernel of the transitive action on six objects cannot contain \(A_6\), so it is trivial by simplicity of \(A_6\) and the trivial center of \(S_6\). This realizes the exceptional outer automorphism on the reports themselves. The single star and the triple of disjoint Petersen edges seen after selecting a root are the local geometry of changes; the six farthest reports exhibit a symmetry with no distinguished root.

Run the [full distance and sensor replay](matching_decoder.py) with Python 3. The classification of minimum reports and the action argument are independent of which initial tournament produced the signs.

