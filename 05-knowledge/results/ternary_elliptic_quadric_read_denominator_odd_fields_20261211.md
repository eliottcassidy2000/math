# Elliptic-quadric affine reads have denominator q also in odd characteristic

Let \(D\) be an elliptic quadric in \(\mathrm{PG}(3,q)\) and use all affine-line rows on \(\mathbb F_q^4\) in directions from \(D\). The integral read cokernel has exponent exactly \(q\) for **every odd prime power** \(q\). Together with the [even-field proof](https://github.com/eliottcassidy2000/math/commit/f613d70a350bd3a21edb51ba8d9a0cc5cca6e3f2), this closes the exact denominator in every characteristic.

Use the norm model of the even-field result: \(K=\mathbb F_{q^4}\), \(E=\mathbb F_{q^2}\), norm \(N:K\to E\). The classes \([N(x)]\in E^\times/\mathbb F_q^\times\) label \(q+1\) projective point orbits, each a size-\(q^2+1\) elliptic quadric. To see the latter, write the condition as one trace-linear equation on \(N(x)\); its polar form is nondegenerate by the trace pairing, and each norm class has \(q^2+1\) projective points. The projective kernel torus of size \(q^2+1\) acts regularly on every orbit. Choose the orbit \(D\) as infinity on the projective line of norm classes. The group \(E^\times/\mathbb F_q^\times\) splits into two square classes of size \((q+1)/2\); call the one containing infinity the first class.

## Usable lines from opposite norm classes

For any two norm classes of opposite square type, choose \(u,v\in K\) with representatives of those norms and relative cross term zero. For a prescribed \(u\), take \(v=u\theta z\), where \(\theta\ne0\) has relative trace zero and \(z\in E^\times\). Then \(\theta^2\) is a nonsquare in \(E\), so \(N(\theta)=-\theta^2\) is also nonsquare there, as \(-1\) is square in \(E\). Varying \(z\) makes \(N(v)/N(u)\) run over all nonsquares in \(E\), exactly the ratios representing opposite projective square classes. All nonzero scalars in \(\mathbb F_q\) are squares in \(E\), so one is free to rescale the prescribed norm of \(v\) by *any* such scalar. The norm map on the line spanned by \(u,v\) is therefore the square map followed by a projectivity between the two branch classes, with **both quadratic twists** available.

Write \(\chi\) for the quadratic character of \(\mathbb F_q\) extended by zero. If the branch classes are \(\infty,b\) with \(b\) in the second class, the two orbit-value vectors on the line have entries \(1\pm\chi(t-b)\) at the finite classes \(t\), and 1 at infinity. Both lines meet \(D\), so both are usable. If the branch classes are finite \(a,b\) from opposite classes, choose the twist with two points at infinity (hence a usable line). Its finite entries are \(1+\chi((t-a)(t-b))\). This is the square-root count for the ratio of the two linear forms vanishing at the branch values: their quadratic-character ratio equals the quadratic character of their product away from the roots, and the value at each root is exactly 1.

## The orbit-value matrix has full rank modulo p

Let \(p\) be the characteristic and \(A=(q-1)/2\). Work temporarily over \(\mathbb F_q\), identifying \(\chi(t)=t^A\) (the integer values \(0,\pm1\) reduce to these). Denote by \(J\) the all-ones orbit vector. Sums of the two infinity twists give \(2J\), and differences give \(2((t-b)^A,0)\), the last entry representing infinity. Since \(p\) is odd, both factors 2 can be divided out.

Let \(\mathcal E=\{j:0\le j\le A,\ \binom Aj\not\equiv0\bmod p\}\). There are \(A+1\) second-class \(b\)'s, so Vandermonde interpolation in \(b\) yields \((t^j,0)\) for every \(j\in\mathcal E\). In particular it gives \((1,0)\).

For any finite first-class \(a\), subtract \(J\) from the finite-branch usable line vectors. These are
\[
 ((t-a)^A(t-b)^A,1).
\]
Interpolate in the same \(A+1\) values of \(b\); this gives \((t^j(t-a)^A,\mathbf1_{j=A})\) for every \(j\in\mathcal E\). Now interpolate in the \(A\) finite first-class values of \(a\). The missing leading coefficient (in \(a\), degree \(A\)) is \(((-1)^A t^j,0)\), already in the earlier span. So the \(A\) evaluations plus that coefficient recover all coefficients in \(a\). After dividing by nonzero binomial coefficients, the available vectors include
\[
 (t^{j+\ell},\mathbf1_{j+\ell=2A}),\qquad j,\ell\in\mathcal E .
\]
The base-\(p\) digits of \(A=(p^f-1)/2\) are all \((p-1)/2\). The elementary coefficient identity obtained by factoring \((1+x)^A\) into powers of \(1+x^{p^i}\) shows that \(\mathcal E\) consists exactly of exponents whose digits are at most \((p-1)/2\). Their sumset is all integers from 0 to \(2A=q-1\), without needing any carries. Thus these vectors have rank \(q\) by their evaluations on the finite classes. Their infinity coordinate is the leading coefficient in degree \(q-1\), whereas \(J\), with constant finite entries and infinity entry 1, breaks that relation. This gives rank \(q+1\).

All original orbit values are integers, so full rank over \(\mathbb F_q\) means a unit minor over \(\mathbb F_p\). Use its inverse over \(\mathbb Z_{(p)}\) to express the exact indicator of the orbit \(D\), not just its residue, as a combination of orbit sums of usable projective lines.

## Read the integral exponent

Every usable projective line represents a plane through the affine origin whose indicator is a sum of original parallel reads. Replace the orbit combination by these plane indicators and subtract the indicators of the origin lines in \(D\). The result is zero away from the origin. If \(s\) is the sum of the plane coefficients with multiplicity, counting projective points gives \((q+1)s=q^2+1\), so \(s\) is a \(p\)-local unit. The value at the origin is \(-qs\), which recovers \(q\) times the origin cell. Translations recover every cell. There is no torsion away from \(p\), by the general fibre-read bound, and augmentation forces a multiple of \(q\). The exact exponent is therefore \(q\).
