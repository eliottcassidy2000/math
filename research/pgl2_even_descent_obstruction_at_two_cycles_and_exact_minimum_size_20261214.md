# Two four-cycles suffice, and eight is the exact minimum obstruction size

The [translated-only obstruction criterion](https://github.com/eliottcassidy2000/abstract-structures/blob/c96a492ab5a8e91f64ac65f99ed21fb607cd6232/cards/marked-ray-escape/quadratic-descent-obstruction.md) and the [three-cycle asymptotic](https://github.com/eliottcassidy2000/abstract-structures/blob/8aa3cbd97478316c06e529f403030fc51d656e6b/cards/marked-ray-escape/sparse-quadratic-obstructions.md) can be made sharp at the first sparse size. In every even field parameter \(q\ge4\), the smallest obstructed bank on \(\mathbb P^1(\mathbb F_{q^2})\) has **eight** points. As \(q\to\infty\), a random bank made of **two** distinct translated-Frobenius four-cycles, with or without the fixed point at infinity, has exactly the forced linear involution with probability \(1-O(1/q)\). Consequently the translated-envelope asymptotic is now uniform for
\[
 2\le m\le q^2/4-2,\qquad s=4m\ \hbox{or}\ 4m+1.
\]
At \(m=1\) there are no obstructions at all. This is an even-characteristic result; the [odd-field harmonic pentagon](https://github.com/eliottcassidy2000/math/blob/b66853f5a2346ec1899d6c02fd31322ba5108252/research/pgl2_f9_fixed_classes_without_fixed_charts_harmonic_pentagon_20261214.md) has a different smallest size and a semisimple norm.

## A single translated cycle always descends

Let \(L=\mathbb F_{q^2}\), \(\tau(x)=x^q+a\) with \(a+a^q=1\), and \(t=\tau^2:x\mapsto x+1\). The four-cycle of a finite point \(x_0\) is the affine plane \(x_0+\langle1,d\rangle_{\mathbb F_2}\), where \(d=\tau(x_0)-x_0\) has trace 1. Translation by \(d\) preserves this four-set and fixes infinity. Its composition with \(\tau\) is a semilinear involution: the square translates by \(1+d+d^q=0\). A semilinear involution over the quadratic field is conjugate to pure Frobenius (here directly translate to eliminate its trace-zero offset). Thus neither size four nor five can obstruct. The translated-only criterion excludes all other positive sizes below eight except the trivial singleton.

## Two four-cycles: find the constant part from its cross-ratios

Translate the first selected four-cycle to \(C_0=\{0,1,a,a+1\}\), renaming \(a\) (which still has trace 1). Let \(C=C_0\), or \(C=C_0\cup\{\infty\}\) if infinity is selected. Put \(y=x^q+a\). The bank is
\[
 B=C\cup\{x,x+1,y,y+1\},\qquad x\notin C_0.
\]
First pretend that \(x,y\) are independent variables over \(L\). Every quartet of \(B\) that meets a moving pair has *nonconstant* cross-ratio. If some variable occurs just once, the cross-ratio is a nonconstant fractional-linear function of that variable. If a variable occurs twice and the other two points are distinct constants \(c,d\), a representative ratio is
\[
 \frac{(x-c)(x+1-d)}{(x-d)(x+1-c)}.
\]
The two monic quadratics have nonzero constant difference (proportional to \(c-d\)). With infinity the formula becomes a ratio of distinct linear polynomials. The case of both entire moving pairs reduces to the same quadratic test over \(L(y)\) with \(c=y,d=y+1\). This verifies all patterns.

Exclude the specializations where a moving quartet has the same unordered cross-ratio as any quartet in \(C\). Each forbidden comparison is a nonzero polynomial of total degree at most two in \(x,y\). On the actual family \(x=r+s v,\ y=r+s v^q+a\) with \(r,s\in\mathbb F_q\) and \(v\notin\mathbb F_q\), the substitution is invertible affine-linear over \(L\). Thus it stays nonzero and has at most \(2q\) zeros on the grid by the elementary polynomial zero bound. There are at most \(69\cdot6\) comparisons if \(|C|=4\), at most \(121\cdot30\) if \(|C|=5\). On the surviving specializations, every projectivity preserving \(B\) must preserve \(C\): it sends constant-target quartets to constant-target quartets, whose union is exactly \(C\).

Any such projectivity is one of at most \(|C|(|C|-1)(|C|-2)\) maps in \(\operatorname{PGL}_2(L)\), determined by the images of three fixed points. If \(g\ne1,t\), it must send \(x\) to one of \(x,x+1,y,y+1\). Each of these four equations is again a nonzero polynomial of total degree at most two after clearing denominators. For the first two it is nonzero because \(g\ne1,t\); for the others use independent \(y\). Hence the number of bad \(x\) is at most \(1004q\) in the eight-point case, or \(7724q\) in the nine-point case. The first-cycle normalization works for every first cycle; selecting a uniform second cycle is the same as selecting a uniform \(x\) outside the first one. Thus the bad proportion is \(O(1/q)\) in both cases. When no extra map occurs the linear stabilizer is exactly \(\langle t\rangle\), so the only twisted lifts are \(\tau,\tau^3\), both of order four, and the class is obstructed. Divide the translated fixed-subset count by \(q\) as in the coset argument to obtain saturation at \(m=2\); complement and the three-cycle theorem give the full uniform statement.

## Existence at size eight for every q

For \(q\ge1024\), \(1004q+4<q^2\), so at least one \(x\) works with \(|C|=4\). For the smaller even fields the following are exact witnesses, in binary polynomial addresses. The modulus includes its leading monomial; test irreducibility by the usual binary Frobenius/gcd criterion. In each row use \(B=(0,a,1,a+1,x,\tau x,x+1,\tau x+1)\). Normalize the ordered frame \((0,a,1)\); check all \(8\cdot7\cdot6\) target frames from \(B\). The only matching target frames are \((0,a,1)\) and \((1,a+1,0)\).

| \(q\) | Binary modulus | \(a\) | \(x\) | \(\tau(x)\) |
|---:|---:|---:|---:|---:|
| 4 | 19 | 2 | 8 | 13 |
| 8 | 67 | 44 | 2 | 32 |
| 16 | 283 | 162 | 2 | 252 |
| 32 | 1033 | 182 | 2 | 384 |
| 64 | 4105 | 64 | 2 | 1216 |
| 128 | 16417 | 6752 | 2 | 4773 |
| 256 | 65579 | 62334 | 2 | 41870 |
| 512 | 262153 | 165590 | 2 | 36818 |

These checks can be reproduced using \(\operatorname{norm}(a,b,c,x)=((x-b)(c-a))/((x-a)(c-b))\), with the frame's first point assigned infinity. Addition in the table is binary XOR. The point of the construction is to combine the cross-ratio observer with the marked translated involution: an extra symmetry has to locate the constant part first. Only then can it be charged to a low-degree equation. Separately counting all ambient projectivities would miss the two-cycle threshold.
