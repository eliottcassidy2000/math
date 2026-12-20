# Exact Frobenius census across the whole generic lag quotient

The [extremal-lag octet table](https://github.com/eliottcassidy2000/math/blob/1585ba7be27b57316d2e1daa2725456d885f09c1/research/gauss-elliptic-extremal-lag-frobenius-marked-octets.md) classifies the possible named permutations on a rational quotient value \(B\). Here we count each of its five conjugacy classes on the **entire** rational quotient, before imposing an extremal or zero-trace condition. In particular the two types pooled by the endpoint signs are distinct in the census, with their counts differing by at most one.

Work over \(\mathbb F_p\), \(p>3\), and omit \(B=\pm8,\infty\). Set \(\epsilon=\mathbf1_{\chi(-1)=1}\), \(\eta=\mathbf1_{\chi(2)=1}\). Let \(a(h)=-h,\ b(h)=1/h,\ c(h)=(h+1)/(h-1)\), and \(z=ab\). The exact table is:

| Named Frobenius class | \((\chi(B+8),\chi(B-8))\) | Count of rational quotient values |
|---|---|---:|
| \(1\) | \((+,+)\) | \((p-3-4\eta-2\epsilon)/8\) |
| \(z\) | \((+,+)\) | \((p-3+4\eta-2\epsilon)/8\) |
| \(a,b\) | \((-,-)\) | \((p-3+2\epsilon)/4\) |
| \(c,zc\) | \((+,-)\) | \((p-3+2\epsilon)/4\) |
| \(ac,bc\) | \((-,+)\) | \((p+1-2\epsilon)/4\) |

When \(2\) is a nonsquare the first two counts coincide; when it is square, the central involution has one extra quotient value. The order-four row is possible here because no supersingular restriction has been imposed. It is forbidden in the extremal family by the quadratic-field restriction. Counts at \(p=23\) are \(2,3,5,5,6\). This table does not split the two positive-sign counts inside the selected extremal polynomial or infer BSD rank.

## Removing the three exceptional fibers

For any group element \(g\), the equation \(h^p=g(h)\) has exactly \(p+1\) geometric solutions on the projective line. The homogeneous equation has degree \(p+1\), and the solutions are simple because Frobenius has zero derivative and a Möbius map has nonzero local derivative in the appropriate charts. Away from the three exceptional fibers a rational quotient has eight distinct lifts, each supplying exactly one \(g\), all in the same conjugacy class. Thus for a class \(C\) its count is \((|C|(p+1)-E_C)/8\), where \(E_C\) is the number of incidences \((h,g\in C)\) on exceptional fibers. Use the [named octet action](https://github.com/eliottcassidy2000/abstract-structures/commit/8c7c517a8a0c1f728caaa1946ebe5e4918300058) for the signs.

- At infinity the punctures \(0,\infty,\pm1\) are rational. There are four incidences with the identity and four with the class of \(a\): \(a\) fixes \(0,\infty\) and \(b\) fixes \(\pm1\).
- At \(B=8\) the four points are \(\pm(1\pm\sqrt2)\). If \(\eta=1\), Frobenius is identity there, otherwise it equals \(z\). Their stabilizers use \(c\) or \(zc\). So the fiber contributes four incidences to the class of \(c\) and four to \(1\) or \(z\) according to \(\eta\).
- At \(B=-8\) the two points satisfy \(h^2=-1\). Their stabilizer is \(\{1,z,ac,bc\}\). If \(\epsilon=1\) this gives two incidences each with \(1,z\) and four with the rotation class. Otherwise Frobenius negates \(h\) and the stabilizer coset gives four incidences each with the classes of \(a,c\).

Subtract and divide by eight. The five counts sum to \(p-2\), the number of generic rational quotient values. A direct enumeration verified the table for all 93 primes from 5 through 499, separating the positive-sign row by whether a rational named lift exists.
