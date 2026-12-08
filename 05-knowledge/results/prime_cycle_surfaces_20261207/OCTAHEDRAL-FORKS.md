# The octahedron in the three Berggren children

An incoming result evaluated the three determinants between Berggren children at the prime 3. Keeping their product reveals a single object over all odd primes. Its six geometric zeros are the six vertices of a regular octahedron. The next prime with exceptional behavior is 17, and the same calculation gives a literal map from 61 to 56. [Incoming ternary sibling law](../berggren_27_catalan_petersen_closure_20261208/README.md)

## Count the parents whose three children remain distinct

**PROVED.** Fix an odd prime $p$ and reduce the projective Euclid parent $[m:n]$ modulo $p$. Use the three children

$$
A=(2m-n,m),\qquad B=(2m+n,m),\qquad C=(m+2n,n).
$$

All three maps are invertible over the field. A collision means that two *child lines* agree. The determinants for $AB,AC,BC$ are $-2mn,-(m^2+n^2),n^2-m^2$. Write

$$
D(m,n)=mn(m^4-n^4).
$$

Then $-2D$ is the product of the three determinants. Its six geometric zeros are distinct in every odd characteristic. Under stereographic coordinates they are $0,\infty,1,-1,i,-i$. Over the complex numbers these are the poles and the four equatorial vertices of a regular octahedron. The determinant type partitions those vertices into the three opposite pairs. This gives the octahedral configuration from the branch operations themselves, without a choice of a solid label for each Fermat prime.

Exactly one pair of children coincides at each rational zero and there are no other collisions. All parent lines here are realized by actual integer Berggren words, by transitivity of the determinant-one branches modulo $p$. The number $u(p)$ of parents with three distinct child lines is consequently

$$
u(p)=p+1-\bigl(5+\left(\tfrac{-1}{p}\right)\bigr)
=\begin{cases}
p-5 & p\equiv1\pmod4,\\
p-3 & p\equiv3\pmod4 .
\end{cases}
$$

The four real-coordinate zeros are rational at every odd prime and the pair $\pm i$ is rational exactly in the first case. Thus **every parent undergoes a collision exactly at the two prime levels 3 and 5**. These are precisely the prime levels where the projected link cycles agree and where the Farey surface is a sphere. The proofs use different data on the same reduced spinors. [Prime-link theorem](PRIME-LINKS.md)

For any $h\ge1$, exactly $5+(\frac{-1}{p})$ projective addresses modulo $p^h$ still have a collision at that precision: in a unit coordinate each root is simple and lifts uniquely. The total number of projective addresses is $(p+1)p^{h-1}$. This extension concerns all modular addresses; the prime-level transitivity assertion already suffices for the counts above.

## The third Fermat prime is singled out by a quadratic character

**PROVED, using Hasse–Weil.** Among all odd primes having at least one parent with three distinct child lines, $17$ is the only prime for which the square class of $D$ is constant on all such parents. In the displayed normalization every one of the twelve nonzero values there is a square. This condition is unchanged as a *constancy* test if one rescales the sextic by a nonzero field element. Changing the representative of a projective parent multiplies $D$ by a sixth power, so even its square class is well defined.

Consider the smooth projective model of $y^2=x^5-x$ in odd characteristic. Its degree-two map to the slope line branches exactly at the six geometric zeros of $D$, so the genus is two. A rational branching parent has one point above it. A rational parent with square nonzero value has two, and a nonsquare has none. Write $s,t$ for the numbers of the last two kinds. Then

$$
s+t=u(p),\qquad \#C(\mathbb F_p)-(p+1)=s-t,\qquad |s-t|\le4\sqrt p .
$$

If the sign is constant, $p-5\le u(p)\le4\sqrt p$, which forces $p\le25$. For $p\equiv3\pmod4$, $x\mapsto -x$ reverses the character because $f(-x)=-f(x)$. For $p\equiv5\pmod8$, an element $i$ of order four is a nonsquare, and $f(ix)=i f(x)$ again reverses the character. These two symmetries give $s=t$ in their respective classes. The only prime $p\le25$ congruent to 1 modulo 8 is 17. For representatives $x=2,3,5,6,7,8$ of the nonbranching pairs $\pm x$ at 17 the values are $13,2,9,1,4,1$, all squares, and $-1$ is a square too. This proves uniqueness. The curve is the classical Bolza curve; only the application to the sibling determinants and the resulting selection criterion are at issue here. [Bolza curve and its branch locus](https://arxiv.org/abs/1904.00793) · [Hasse–Weil bound, Theorem 3.2.1](https://www.ias.edu/sites/default/files/David%20Harvey%20pointcounting.pdf#page=14)

| Prime | Parent slopes | Collision parents | Three distinct children | Split / nonsplit among these |
|---:|---:|---:|---:|---:|
| 3 | 4 | 4 | 0 | 0 / 0 |
| 5 | 6 | 6 | 0 | 0 / 0 |
| 17 | 18 | 6 | 12 | 12 / 0 |
| 19 | 20 | 4 | 16 | 8 / 8 |
| 37 | 38 | 6 | 32 | 16 / 16 |
| 59 | 60 | 4 | 56 | 28 / 28 |
| 61 | 62 | 6 | 56 | 28 / 28 |
| 257 | 258 | 6 | 252 | 156 / 96 |

Exactly the primes **59 and 61** give 56 parents with three distinct child lines: the formula allows only $56+3$ and $56+5$, and both are prime in the required class. At 61 the six collision parents give $62-6=56$; at 59 only four are rational and $60-4=56$. At 17 the independent identities $18-6=12$ and $19+37=56$ (on the mixed simplex shelves) can therefore be compared with a specific loss of information. Counting the 56 parents forgets whether the two nonreal octahedral vertices descended to the ground field. The square-class counts agree for these two primes as well, so one must retain the rational ramification count to tell them apart by these measurements. This gives an exact arithmetic relation between the requested numbers, with the unrelated smooth-sphere classification as a separate theorem. [Dimensions and shelves](DIMENSIONS.md)

The sextic distinguishes 3 and 5 by complete collision, then 17 by a uniform quadratic character on surviving parents. At 257 both signs occur, as they must at 65537 and at every prime above 25 with nonempty survivors. Any further geometric selector for individual Fermat primes therefore needs additional information. The binary graph-cover characterization applies uniformly to every odd prime, including any future Fermat prime. [Exact replay](replay.py) · [Graph-cover criterion](PRIME-LINKS.md)

## Why the same 18 slopes can receive 257 and carry 65537

**PROVED, composing the preceding classification with the incoming path-mirror theorem.** On the complete slope graph at 17 choose the ordered Hamilton path $\infty,0,1,\ldots,16$. This mark uses the affine origin and the unit translation recovered from the tree. It breaks the full projective symmetry. The 18 sites now have 17 spine edges and $\binom{18}{2}-17=136$ other edges. Two different operations on this *same marked board* recover the fourth and fifth known Fermat numbers. [Incoming 257 path mirror and field tower](../fermat257_path_mirror_field_tower_20261208.md)

* To obtain the **136 chord labels from 257 paths**, take the transitive tournament on ten ordered sites and reverse just its extreme arc. Besides the increasing path, a Hamilton path specifies a subset of the eight interior sites for the increasing run before the reversed arc, with the remaining sites following it. Reflecting the labels and reversing the path acts by reverse-complement on the eight bits. Write the first four as $a$, and read the reverse-complement of the last four as $b$. The symmetry interchanges $a,b$. Discard the separately fixed increasing path. The resulting orbits are unordered pairs with repetition $0\le a\le b<16$. Numbering the 18 slope sites from 0 to 17 in the displayed order, send the pair to the nonspine edge $(a,b+2)$. This is a bijection; the inverse subtracts two from the larger endpoint. In particular the sixteen diagonal pairs are the span-two edges.
* To obtain **65537 actual Hamilton paths**, make the 18-site tournament increasing except for its extreme arc. This uses the same marked order. Each subset of its sixteen interior sites again supplies a path through that reversed arc, and the increasing path supplies the extra one. Thus its path count is $2^{16}+1=65537$.

The coincidence of **successive** Fermat rungs has a sharp index condition. Put $F_s=2^{2^s}+1$ and suppose $p=F_s$ is prime so that its modular slope graph exists over $\mathbb F_p$. The mirror of the $F_{s+1}$-path construction pairs two half-words, each with $p-1$ possible values. Its nonexceptional orbits label the chords on $p+1$ sites by the same formula. The extreme-arc tournament on those sites has $1+2^{p-1}=F_{2^s}$ paths. It carries the *next* number $F_{s+2}$ exactly when $2^s=s+2$. The unique nonnegative solution is $s=2$, hence $p=17$. This criterion works whether or not the more distant Fermat **numbers** it names are prime.

The arithmetic and geometric parts now meet at a particular prime for two independently testable reasons: the octahedral character is constant there, and its slope board fits two successive Fermat path counts. The five Platonic solids still come from the three spherical levels with polar duality. The two theorems share the tree, the slope points and a marked board, while assigning different roles to their five objects. An additional Fermat prime would enlarge the class of binary graph covers. It would change neither of these uniqueness proofs.
