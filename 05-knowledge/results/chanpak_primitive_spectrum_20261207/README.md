# Building Chan–Pak heights from primitive triangles, three different ways

**Scope.** Explicit families and finite calculations, not a proof that every positive odd height other than 7 and 21 occurs. This extends [the Moore–Chan–Pak primitive-height Pell rails](../moore_chanpak_primitive_pell_20261207/README.md) and [the marked tournament core bank](../chanpak_7_21_clock_carry_20261207/DEPTH-ELEVEN.md). The [companion](PROPORTIONS.md) separates absolute coverage, individual height frequencies and the shape of the bulk.

## 1. Odd leg is a multiplication interface, not a proof of realizability

For an odd target \(H>1\), a primitive triangle with odd leg \(H\) has a unique unordered pair of coprime odd factors \(u<v\), \(uv=H\):
\[
(H,b,c)=\left(uv,\frac{v^2-u^2}{2},\frac{v^2+u^2}{2}\right).
\]
Conversely \(c-b=u^2,c+b=v^2\). The \(2^{\omega(H)-1}\) choices assign each whole prime-power block of \(H\) to one of the two sides. A split is **productive** if both sides have actual tournament witnesses: an ordered join gives height \(uv\) in the sum of their orders. Rank those choices by the actual vertex cost, not by how close \(u,v\) are geometrically. Reversing the order of the factors keeps the number but changes the order of their strong components unless the pieces already match. The \(u=1\) chart is always available but constructs nothing new about \(H\).

This route requires keeping both a primitive and a nonprimitive record of admissible joins. For example, \(25\) has no nontrivial coprime split, but can be built as \(5\cdot5\) on eight vertices, or directly on six. The direct construction is shorter, but the longer joined construction wins in eventual multiplicity, as the companion proves. In contrast \(49\) and \(63\) really cannot be decomposed into smaller nontrivial Hamiltonian counts because 7 and 21 are forbidden; each needs a strong core. They appear first at orders seven and eight respectively. For \(57=3\cdot19\), a direct board is available on seven vertices even though the product chart matters more for the eventual number of witnesses.

If raw triangle charts are used as a sampling population, they already bias counts toward many-prime integers. Among odd legs up to \(X\) there are \((1/\pi^2+o(1))X\log X\) primitive triples. Indeed \(2^{\omega(H)}=\sum_{d\mid H}\mu^2(d)\); odd squarefree integers have density \(4/\pi^2\), giving the stated logarithmic sum after counting odd multiples and halving to forget the order. For equal weight per target height, divide each chart's weight by \(2^{\omega(H)-1}\) before measuring success. This normalization is independent of the labeled-board, isomorphism-class, or tiling weights.

## 2. Odd leg plus two is an actual local operation

Make a cyclic three-block tournament \(A\to B\to s\to A\), where \(A,B\) are transitive of lengths \(a,b\ge1\) and \(s\) is a singleton. A Hamilton path with \(s\) internal is uniquely determined by the nonempty subset of \(A\) after \(s\) and the nonempty subset of \(B\) before \(s\). Within each of the four partial blocks the order is forced. There are two more paths, with \(s\) first or last. Hence
\[
H=2+(2^a-1)(2^b-1).
\]
If \(\gcd(a,b)=1\), the two Mersenne factors are coprime, so the odd leg \(H-2\) is primitive (apart from the degenerate both-one case). This is a genuinely different rule from ordered join: the seven gap cannot be an individual multiplicative factor in a join, but factors of the *shifted* target need not be Hamiltonian counts.

With \(a=2\) and \(b\) odd this constructs \(3\cdot2^b-1=23,95,383,\ldots\) for \(b=3,5,7,\ldots\), in \(b+3\) vertices. At 23, the primitive odd leg is \(21=3\cdot7\), giving \((21,20,29)\). Thus **21 is forbidden as a count, but it supplies the two nonempty-subset multiplicities for an exact 23-path tournament**. Neither a tournament with 7 paths nor one with 21 paths was inserted. The additive two routes are the two ends of a marked vertex, not two unused vertices.


The shifted chart admits a deterministic inverse. Restrict to \(1\le a<b\). Then \(v_2(H-3)=a\), since \(H-3=2^{a+b}-2^a-2^b\). Once \(a\) is read, the other Mersenne factor determines \(b\). Thus there are no duplicate heights among strict pairs. Since \(\log_2 H=a+b+O(1)\), the number of distinct heights \(\le X\) contributed by the strict **primitive** pairs is
\[
(3/(2\pi^2)+o(1))(\log_2 X)^2.
\]
Indeed the triangle \(1\le a<b,\ a+b\le L\) has area \(L^2/4+O(L)\) in lattice counting, and Möbius inversion for \(\gcd(a,b)=1\) gives the factor \(6/\pi^2\). This gives an exact construction grammar with a reversible choice, rather than relying on unrelated presentations of the same height.

## 3. Hypotenuse as the path count: two infinite rails, plus a real leg swap

The hypotenuse route is arithmetically narrower: an odd \(H>1\) is a primitive hypotenuse exactly when all its prime factors are 1 modulo 4. In Gaussian integers choose a full prime-power factor from one of each conjugate pair; choosing both would make the legs nonprimitive. Up to units, exchange, and overall conjugation this gives \(2^{\omega(H)-1}\) shapes. In particular hypotenuses alone cannot exhaust the odd targets (their natural density is zero by sieving primes 3 modulo 4). The Moore norm-height \(q^2+q+1\) rail has only \(O(\sqrt X)\) labels below \(X\); that is another sparse constructive chart, not an exhaustive one.

Two exact infinite realizations from the marked core bank use \(B=2^k\), \(k\ge1\).

**Rail A, even leg one short of \(c\).** Use core P, apex mask 36, and flank addresses \(x=2B,\ y=3B-1\). The path polynomial is
\[
H=1152B^2+144B+5=(24B+1)^2+(24B+2)^2 .
\]
Indeed the profile coefficients in the order \(h,q,t,c,r,e,k_0\) of the [two-flank formula](../chanpak_7_21_clock_carry_20261207/DEPTH-ELEVEN.md) are \((3,192,171,60,3,0,59)\), and \(f(x)=2B,\ f(y)=f(2)=2\). Write \(t=24B\). The consecutive Gaussian parameters \(t+1,t+2\) are coprime of opposite parity; they give a primitive triangle with \(c=H\) and \(c-b=1\).

At **every \(k\equiv3\bmod20\)**, this same \(H\) has a second primitive triangle in which **the longer leg switches parity**. In that progression \(5\mid H\) but \(25\nmid H\), checked at \(k=3\) and carried by the order 20 of 2 modulo 25. Also \(2+i\) divides \((t+1)+i(t+2)\), by reducing its real and imaginary parts after multiplication by \(2-i\) modulo 5. Replace this one Gaussian prime by its conjugate. After taking the absolute value of the imaginary parameter, the new pair is
\[
u'=(7t+11)/5,\qquad v'=(t-2)/5.
\]
Their norm is \(H\). The Gaussian transformation cannot create a common prime other than 5 (its integer numerator matrix has determinant 25); 5 cannot divide both since \(25\nmid H\). The original larger leg is \(2(t+1)(t+2)\) and even; the alternative larger leg is odd since \(u'/v'>7>1+\sqrt2\). At \(k=3\) the two triangles are \((387,74884,74885)\) and \((71997,20596,74885)\). The first is the correct choice for minimizing the gap to the **even** leg; the second is an explicit alternative if the shape is required to have the **odd** leg longer. This is a shape change at fixed path count, not an automatic change of tournament.

There are nevertheless at least two nonisomorphic tournament witnesses on \(2k+12\) vertices for every Rail A height: take the displayed tournament and its converse. In the original board the first left flank bits are \(10\ldots0\), the right flank out-tags are \(0^k10\), and the apex outdegree is 4. The three smallest right-flank scores are \(1,1,3\), all core scores are at least 3, and no vertex has outdegree 2. The third vertex of the left flank has outdegree \(n-3\). Thus its converse has score 2 and is nonisomorphic. Choose either depending on which orientation is meant to be marked; the height alone does not make the choice.

**Rail B, odd leg two short of \(c\).** Use core L, mask 123 and \((x,y)=(4B,B)\). Coefficients \((5,256,32,231,0,5,37)\) and \(f(x)=x,\ f(y)=y\) yield
\[
H=1024B^2+384B+37=(32B+6)^2+1 .
\]
Take Euclid parameters \(32B+6,1\). This primitive triangle has \(c-a=2\) and its odd leg is the larger. So this is the other dominant-leg chart without any prime-power restriction on \(B\) beyond dyadic address growth. Neither rail means that every hypotenuse height is represented by that template.

## 4. A finite test of choices where the geometry changes in one flip

In the exact census, size eight misses nine heights within its observed maximum 661 other than 7 and 21:
\(611,615,617,619,623,625,635,647,655\).
All nine have now been witnessed on nine vertices, by the outgoing masks in the [replay](replay.js); hence nine is their minimum. All other represented heights remain represented on nine vertices by adjoining a source.

The most revealing comparison is **617 versus 619**. Both first occur on nine vertices. The former is a primitive hypotenuse since \(617=19^2+16^2\), giving \((105,608,617)\); the latter is 3 modulo 4, hence cannot be an odd primitive hypotenuse. There is a genuine **single-arc switch** between the two counts. The ordinary eight-vertex core has 39 paths and outgoing masks
\[
(80,1,3,7,14,31,62,127).
\]
Appending apex 8 with outgoing mask 163 or 227 flips only the comparison with vertex 6. A literal enumeration of the \(9!\) orders gives 552 shared paths, 65 lost, 67 gained, exactly \(617\to619\). So even at fixed core and minimum order a local move can cross in and out of the hypotenuse chart; the chart is an organizer of constructions, not a membership invariant of the path spectrum.

**How to choose.** Keep distinct ledgers for the height, its arithmetic presentations, and its graph witnesses. For a shortest witness, compare actual vertex costs of productive factor splits, marked-vertex constructions, and direct templates. For plentiful witnesses at large fixed size, prefer the split with more realized strong components, by the [eventual multiplicity polynomial](PROPORTIONS.md). If geometry is the objective, retain the sign of each Gaussian prime choice and the intended dominant leg. None of those selection rules replaces the direct search for missing prime heights.
