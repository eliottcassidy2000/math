# Exact joint norm–displacement compatibility at every dyadic slope

Extend [the displacement table](https://github.com/eliottcassidy2000/math/blob/6dc9f6cd1be4fb76a666681fb843ae2caa734a85/research/riemann-crossed-dyadic-all-slope-quadratic-displacement.md) and [the separate norm table](https://github.com/eliottcassidy2000/math/blob/b56b01655f67c2894dd09d25ac60ce73df4884f8/research/cauchy-hodge-ramified-quadratic-conjugation-and-norm-all-fields.md). In the ramified quadratic factor Q_e=(D/2^eD)^×, e≥3, put N(x)=x bar(x) and delta(x)=bar(x)/x. The joint image has **index two** in the product of the two individual images. The compatibility condition is:

* For even d=r², the norm mod 8 is 1−d if the displacement starts at uniformizer depth three, and 1 otherwise.
* For odd d≡3 mod4, split the displacement as (−1)^s times a deep displacement, where s=0 or 1 and the deep displacement has depth at least four. Write t=1 if it has exact depth four, else t=0. The norm is 5^t(−d)^s modulo 8.

Thus the named displacement −1 forces norm **1 mod 8** in the i-field but **5 mod 8** in the sqrt(3)-field, at every e≥3. Their separate displacement groups agree at every e, and their unmarked unit groups agree at e=3; the paired reads distinguish them already there.

## Proof

In the even case write the unit as a(1+yr) with a odd. The norm a²(1−dy²) gives the two residues as y is even or odd. The displacement (1−yr)/(1+yr) differs from 1 at depth 3+2v2(y), under v(2)=2. In the odd case, factor out r if the scalar coefficient was even, leaving a(1+yr) with a odd and y even. The displacement of r is −1 of depth two, and its norm is −d. The deep ratio now has depth 2+2v2(y), while its norm factor is 1−dy², which is 5 modulo 8 exactly when y/2 is odd. This proves the bit formula. The depth inequalities and bits can all be read modulo 2^e at e≥3; the identity has infinite depth.

For each displacement, multiplying a realizing unit by a rational unit sweeps the whole indicated norm coset, since the rational unit squares are exactly the residues 1 modulo 8. This proves sufficiency and index two. The joint kernel has eight elements: the four scalar square roots of 1, times the fixed involution 1+2^(e−1)r. On the quadratic factor both Tate groups are C2²: fixed modulo norms has this form by the rational index two and separate fixed involution; norm-one modulo displacement has size four and is killed by squaring, since for norm-one x the ratio bar(x)/x equals x^(-2). Thus the two Tate groups also forget the marked compatibility bit.

Under the partial crossed order's twisted ratio, the other rational unit factor stays fixed. This is about the coefficient order, not the geometric cycle image.
