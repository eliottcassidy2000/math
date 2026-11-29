# One five-bit circuit mask on eleven digits and twenty-five elliptic points

**PROVED with finite-exact six-point census.** A single five-bit record has three explicit readings. Its distance from the constant masks and the denominator of a five-term tetrahedral trace specify the isomorphism class of an eleven-vertex circulant. On the 25 elliptic points, each of its 30 nonconstant settings gives a tournament containing all 56 six-vertex classes. Each constant setting contains exactly 21. The 32 settings all have simple square-sum circuit witnesses at order 29.

## The five conjugates and the five torsion differences

Put \(K=\mathbb Q(\zeta_{11})^+\). The modular elliptic curve \(X_1(11): y^2+y=x^3-x^2\) has five rational points. Over \(K\) its group is cyclic of order 25 and its rank is zero. Five rational cusps, another five cusps over \(K\), and fifteen noncuspidal points comprise the 25. On this modular curve those last fifteen are the markings of three elliptic curves over \(K\) having an order-eleven point. [Najman, proof of Theorem 1 and Remark 2](https://doi.org/10.1017/S0017089514000421) · [Curve data](https://www.lmfdb.org/EllipticCurve/Q/11/a/3)

Use additive coordinates on those 25 points with a chosen generator. The rational subgroup consists of the multiples of five. The residue characteristic two identifies the specific generator of the quintic Galois action. Arithmetic Frobenius \(\sigma_2\) squares \(\zeta_{11}\) and generates the real Galois group. At the same prime the reduced elliptic curve has five points: both \(x=0,1\) give two solutions, and there is the point at infinity. Its Frobenius satisfies \(X^2+2X+2=0\) as an endomorphism. Reduction is injective on prime-to-two torsion. On the cyclic subgroup of order 25 its multiplier must be \(1+5j\), since it fixes the rational subgroup. Substitution gives \(5+20j\equiv0\bmod25\), hence the multiplier is **6**. [Frobenius characteristic equation, Sutherland, Lecture 8](https://math.mit.edu/classes/18.783/2019/LectureNotes8.pdf)

For a square-sum circuit on \([29]\), let \(z_k\) record the parity of the number of edges with root \(k\). Use the existing marking \(d=k-1\) for \(k=2,\ldots,6\); the omitted bit satisfies \(z_7=z_3+z_5\). The five real periods are \(\theta_d=\zeta_{11}^d+\zeta_{11}^{-d}\) for \(d=1,\ldots,5\). Frobenius permutes them in the order \((1,2,4,3,5)\), i.e. the circuit roots occur in the order \((2,3,5,4,6)\). Write \(c_i=z_{1+d}\) in this order, with indices modulo five. Use the same order for the inverse-difference pairs \(D_i=\{6^i,-6^i\}\) in the elliptic point group. With the initial group generator and the inherited square-root marking fixed, the two five-cycles are equivariantly identified. [Square-sum signatures and simple witnesses](../square_sum_fano_moore_trades_20261129/README.md)

## A Pollock trace on all 32 settings

**PROVED.** For any algebraic integer \(a\in K\), consider the sum of the five conjugates of the tetrahedral polynomial,
\[
 S(a)=\mathrm{Tr}_{K/\mathbb Q}\frac{a(a+1)(a+2)}{6}.
\]
Reduce \(a\) modulo two and express its five coefficients in the period basis above as \(c_0,\ldots,c_4\). The denominator of \(S(a)\) in lowest terms is exactly
\[
 1+Q(c),\qquad Q(c)=\sum_i c_i+\sum_i c_ic_{i+1}\quad\text{in }\mathbb F_2 .
\]

Indeed, for distinct period labels \(d,e\), the identity \(\theta_d\theta_e=\theta_{d+e}+\theta_{d-e}\) gives trace \(-2\), while \(\mathrm{Tr}(\theta_d^2)=9\). The Gram matrix is the identity modulo two, so the five periods form a self-dual basis in \(\mathcal O_K/2\mathcal O_K\). Squaring rotates this basis: \(\theta_d^2=2+\theta_{2d}\). Thus \(\mathrm{Tr}(a^3)=\langle a,a^2\rangle=\sum_i c_i c_{i+1}\bmod2\), and \(\mathrm{Tr}(a^2)=\sum_i c_i\bmod2\). Their sum is the numerator of \(6S(a)\) modulo two. Modulo three the numerator is \(\mathrm{Tr}(a^3)-\mathrm{Tr}(a)\equiv0\), since cubing commutes with the sum of the conjugates in characteristic three. Both traces are rational integers. This proves the assertion for every lift of the five bits.

On a nonconstant circular word, \(Q(c)\) is the parity of the number of runs of ones. There are twenty masks with a single nonempty proper interval of ones, ten with two runs, and two constants. Exactly the twenty single-interval masks give strict half-integers. Complementation leaves \(Q\) unchanged. Because \(\sum_d\theta_d=-1\), this also proves invariance of the denominator under every translation \(a\mapsto a+t\), \(t\in\mathbb Z\). Every parity word is attained on actual integers of \(K\) by taking the indicated sum of periods; translating sufficiently far makes all five real arguments positive. For nonconstant words the five arguments are algebraic conjugates, hence this result concerns a traced analogue of Pollock's five-integer-summand question. The [prior Pollock moment lifts](../fermat_fields_moore_gram_and_pollock_lifts_20261126/README.md) also distinguish a finite-field probe from positive integral summands. [Exact group-ring replay](quintic_trace.py)

Use these five bits to toggle the five inverse-difference classes in the eleven-point Paley tournament. The squares modulo eleven permute the coordinates cyclically and preserve the Paley base. Negation exchanges it with its converse and complements the mask. The multiplier orbits give precisely the isomorphism classes of the eleven-point circulants by the [prime-order classification](../elliptic_point_tournaments_4_10_11_20261129/README.md). The two numbers
\[
    \min(|c|,5-|c|),\qquad \operatorname{denom}S(a)
\]
recover **all four classes**. Indeed every word folds to weight zero, one or two under complementation, and the two weight-two rotation orbits are adjacent and separated pairs. Here \(a=\sum_d z_{d+1}\theta_d\) realizes the mask directly.

| Folded weight | Trace denominator | Number of masks | Eleven-point Hamilton paths | Induced six-point types on the lifted 25 points |
|---:|---:|---:|---:|---:|
| 0 | 1 | 2 | 95,095 | 21 |
| 1 | 2 | 10 | 93,027 | 56 |
| 2 | 2 | 10 | 92,411 | 56 |
| 2 | 1 | 10 | 93,467 | 56 |

**The raw mask is an elliptic abscissa.** Put \(x=a\bmod2\in\mathbf F_{32}\), in the period coordinates used in the table. The characteristic-two reduction of \(X_1(11)\) has equation \(y^2+y=x^3+x^2\). The image of the additive map \(y\mapsto y^2+y\) is the absolute-trace-zero subspace (its kernel has two elements, its image is annihilated by trace, and the trace is nonzero). Thus precisely the twelve integral-trace masks are abscissas of the curve, with two points over each. Together with infinity these account for exactly 25 points. Reduction injects the characteristic-zero cyclic group of order 25 because this torsion is prime to two and reduction is good. The equality of group sizes makes reduction a bijection. The two constant masks give \(x=0,1\), each with two rational reductions, completing the five rational points with infinity. **All twenty new quintic points therefore lie two-to-one over the ten masks of the single eleven-point tournament class of height 93,467.** Over both members of an inverse pair \(P,-P\) the abscissa agrees. The twenty strict half-integral masks give the forty affine points on the twist \(y^2+y=x^3+x^2+1\), since the trace of 1 in degree five is one. Adding infinity makes its group cyclic of prime order 41. Its Frobenius at two acts there by multiplication by 10: the curve has one point over \(\mathbf F_2\), so the multiplier solves \(u^2-2u+2=0\pmod{41}\); of the roots 10 and 33 only 10 has fifth power one.

This denominator law extends beyond degree five. For any number field of degree \(d\) in which 2 is inert, the reduction of its trace agrees with absolute trace on \(\mathbf F_{2^d}\). The same trace-of-a-cube argument at 3 still holds. Consequently the number of residue classes giving integral traced tetrahedral sums is
\[
 \frac{\#X_1(11)(\mathbf F_{2^d})-1}{2}
 =2^{d-1}-\frac{(-1+i)^d+(-1-i)^d}{2}.
\]
Indeed every qualifying abscissa has two ordinates, and the roots on Frobenius are \(-1\pm i\) since \(a_2=-2\). For odd \(d\), this is \(2^{d-1}+2^{(d-1)/2}\) at \(d\equiv1,7\bmod8\), and \(2^{d-1}-2^{(d-1)/2}\) at \(d\equiv3,5\bmod8\). The quintic count of twelve is the smaller value at degree five.

The pinned 32-point square-sum Hamiltonian necklace lies in the first row by its zero signature. At order 29 every mask, including both constants and all three nonconstant rows, already has a simple circuit witness.

## The six-point census and the cost of breaking Galois symmetry

Write an orientation of the elliptic point group \(C_{25}\) as a twelve-bit skew rule, with bit \(d-1\) choosing \(+d\) and zero choosing \(-d\) for \(1\le d\le12\). A tournament in this class has arrows \(P\to Q\) when \(Q-P\) is chosen. Galois invariance fixes the signs of each of two five-cycles on unsigned unit differences, with the two kernel signs free. Some representatives of the unsigned pairs turn over under multiplication, so the correct coordinate operation is *transport of the actual signed choice*. This gives sixteen invariant rules, all isomorphic to the regular five-point carousel substituted into itself. Earlier work computed the four arc orbits of this 25-point tournament. [Invariant rule, intrinsic blocks and arc orbits](../elliptic_point_tournaments_4_10_11_20261129/README.md)

The modular-curve partition has its own two exact readings. Galois fixes the cusp locus, and its five new cusps must be one entire nonrational block. Thus the ten cusps always give an ordered join of two carousels, with exactly \(15^2=225\) Hamilton paths. The fifteen noncusps form the other three blocks. Each of Najman's three underlying curves has a distinct rational \(j\)-invariant (Remark 2), so its five markings are exactly one such Galois orbit. Across the sixteen invariant rules the three noncuspidal blocks lie in transitive order in eight rules and in cyclic order in eight. To see the split, normalize the omitted nonrational quotient site to 1 by a unit mod 5. Among the four skew rules on the five quotient sites, the triple \(\{2,3,4\}\) is cyclic in exactly two. The four internal choices preserve the result. Thus the fifteen noncuspidal points have either **3,375 or 193,215,375** Hamilton paths. In the transitive case multiply three heights. In the cyclic case use the ordered nonempty path-cover counts \((f_1,\ldots,f_5)=(15,90,210,240,120)\) of a carousel, with \(f_6=0\). The runs on the three blocks must rotate, so for each \(t\ge1\) the visit counts are cyclic shifts of \((t,t,t),(t+1,t,t),(t+1,t+1,t)\). Choosing the first visited block gives total \(3\sum_{t=1}^5(f_t^3+f_t^2 f_{t+1}+f_t f_{t+1}^2)\). This count retains which modular points are cusps, extra information lost in the unmarked 25-point tournament.

There are exactly twenty Galois-stable six-point subsets, each a choice of one of the five fixed points and one of the four nontrivial length-five Galois orbits. In an invariant rule each such orbit is a full carousel block and its rational neighbor is a source or a sink for the entire block. There are ten marked sets of each orientation, all with fifteen Hamilton paths. In contrast, over all \(\binom{25}6=177100\) six-point markings the same tournament has **21** induced isomorphism classes, with Hamiltonian counts \(1,3,5,9,15,17,23,27,33,37,41,45\). Every such six-point marking uses at least two blocks and repeats some block. The repeated block is a proper homogeneous set, which immediately excludes every indecomposable six-point tournament.

**FINITE-EXACT.** Classify all 4,096 translation-invariant rules by Hamming distance from the nearest Galois-invariant rule.

| Distance in difference-rule bits | All rules | Contains every six-point Hamilton count | Contains all 56 six-point classes |
|---:|---:|---:|---:|
| 0 | 16 | 0 | 0 |
| 1 | 160 | 160 | 160 |
| 2 | 720 | 720 | 720 |
| 3 | 1,600 | 1,600 | 1,560 |
| 4 | 1,600 | 1,460 | 1,400 |

In particular exactly **3,840** rules are six-universal. To prove the last column of the earlier mask table, begin at any of the sixteen invariant rules and toggle the selected \(D_i\). Toggling the whole orbit gives another invariant rule. Every nonconstant word is at distance one or two from one of these two endpoints. This establishes the claim on the entire five-cube. The real semicircle on \(C_{25}\), represented in suitable coordinates by all twelve bits set, has just six induced six-point isomorphism classes. A larger edit distance can therefore destroy universality.

[quintic_deck.py](quintic_deck.py) canonicalizes all 32,768 labeled six-tournaments using each relabeling of the 56 repository representatives. Each six-set in \(C_{25}\) has trivial translation stabilizer since its size is coprime to 25. The script encodes one representative for each of 7,084 cyclic gap necklaces, evaluates all fifteen edges under every difference rule, and multiplies frequencies by 25 when reporting the full deck. It prints the individual class IDs and their multiplicities for the invariant rule.

A single rule edit reverses 25 physical arcs. A different sharp answer holds if each arc is available separately. At invariant representative 396, an internal single reversal gives just 23 six-types; either external orbit gives 54 types and already every six-point Hamilton count. Its only two omitted classes are IDs 27 and 44 of heights 29 and 45 in the [six-class index](../../../session212/cycle-levels/classes6.rows) (zero-based row numbers). The completeness radius for physical reversals is **two**. For example reversing \(\{0,1\}\) and \(\{2,15\}\) gives all 56 types. Among all \(\binom{300}2\) unordered pairs exactly **6,000** work. All successful pairs consist of two vertex-disjoint external arcs. On fixing an arc in either external orbit, exactly 48 of the remaining 299 are successful partners. Each orbit has size 125, giving \((125+125)48/2=6000\). [All four arc orbits and their exact second-edit scan](quintic_arcs.py)

## Which Fermat primes see five points or twenty-five

For a prime \(p\ne11\), the Frobenius on \(K\) is its class modulo \(11\) up to sign. The congruences for \(F_m=2^{2^m}+1\) with \(m\ge1\) repeat modulo eleven with the four residues \(5,6,4,10\), because \(2^m\bmod10\) runs through \(2,4,8,6\). For a prime \(F_m\) this gives **trivial quintic Frobenius exactly when \(4\mid m\)**; in the other cases it generates the quintic group. The initial \(F_0=3\) is inert. Thus among the five known Fermat primes, 65,537 is the first whose Frobenius fixes all 25 elliptic points in this field. At the four earlier primes the Frobenius action on the characteristic-zero quintic points fixes just the five rational ones. Consequently at split primes all 3,840 universal difference rules are available under Frobenius invariance; at the inert Fermat primes the invariant rules contain only 21 six-point types. This describes the Galois action on the specified torsion group. Counting the points of the full elliptic curve over a residue field is a separate operation.

There is also a degree obstruction on the characteristic-zero side. The real subfield of the cyclotomic field of a Fermat prime has degree a power of two. Every finite compositum of these fields has two-power degree, hence intersects the quintic field in \(\mathbb Q\). Adjoining these constructible real cyclotomic fields cannot by itself acquire any of the twenty new points of \(X_1(11)(K)\), since their coordinate fields are \(K\). This links the regular-polygon criterion and the torsion growth through an actual field intersection. [Prior Fermat-field and Pollock work](../fermat_fields_moore_gram_and_pollock_lifts_20261126/README.md)
