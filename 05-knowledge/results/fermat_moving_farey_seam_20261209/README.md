# Moving the Fermat Farey seam: chamber jump and exact sign energy

This continues the [seven-depth ceiling](../fermat_factor_seven_depth_farey_20261209/README.md)
and the [older Fermat circle cap](../fermat_circle_cap_20261203/README.md).
Write \(L=2^n,\ U=2^{L/2},\ N=U^2+1\). When \(N=pq\) with
\(1<p\le q<N\), write \(p=1+Dr,\ q=1+Ds,\ D=2^t\),
\(r+s=Dh,\ rs+h=2^{L-2t}\). The inherited bound is
\(n+2\le t\le\lfloor(2L-1)/7\rfloor\) for \(n\ge2\).
The notation p,q here allows composite divisors.

## Round 1: let Euler's coordinate move

Work in the integer frame \((a-bi)(c+ei)=U+i\), hence
\(a^2+b^2=p,\ ae-bc=1\). The normalized Euler arm was
\(b=U/D^2\); unlike the earlier fixed-b theorem, here b may be
any power of two and we initially impose **no carry equality**.

**The normalized arm exists only at \(F_5\)**, for a proper factor
with \(n\ge2\). First \(bU+a=pe\) implies
\(a\equiv D^{-2}\equiv r^2\pmod p\). If \(r<D\), then
\(p-r^2=r(D-r)+1\ge D>\sqrt p\); thus \(|a-r^2|<p\) and
\(a=r^2\), recovering the equality of the two carry readings.
If \(r>D\), since r is odd and D even, \(r^2>p\).
Set \(j=(r^2-a)/p>0\) and \(k=r-Dj\). Then \(a=rk-j\).
For \(k\le-1\) its magnitude exceeds r; for \(k\ge2\),
\(j<r/D\) gives the same contradiction to \(|a|\le\sqrt p<r\).
Parity forbids \(k=0\). At \(k=1\) and \(j\ge2\),
\(((D-1)j+1)^2>D^2j+D+1=p\) for \(D\ge16\);
at \(j=1\) the norm equation requires \(b^2=D+1\), impossible
for a power of two b. Thus only the first case survives.

Set \(b=2^m\); then \(L=4t+2m\) and
\(2^t r=r^4+2^{2m}-1\), so \(r^3<2^t\) when m>0.
The case m=0 forces \(r=1,t=0\); m=1 is excluded mod 4.
If \(2m=t\) then \(L=5t\) is not a power of two.
If \(2m>t\), then \(v_2(r^4-1)=t\), so \(r\equiv\pm1\bmod2^{t-2}\).
But \(r<2^{t/3}<2^{t-2}-1\) for \(t\ge4\), forcing \(r=1\),
inconsistent with this case. If \(2m<t\) and m>=3, put
\(K=2^{2m-2}\ge16\). Then \(r\mid 4K-1\) and \(r\equiv\pm1\bmod K\).
For r>1, \(r\ge K-1\), so the odd cofactor \((4K-1)/r\) is 1 or 3.
It cannot be 3, since \(3(\pm1)\not\equiv-1\bmod K\).
Then \(r=4K-1\), making \(2^t=r^3+1=(r+1)(r^2-r+1)\)
with a nontrivial odd factor. The case r=1 would give \(2m=t\).
Only m=2 remains: \(r\mid15\) leaves \(r=1,3,5,15\),
and \(2^t=r^3+15/r\) selects \(L=32,t=7,r=5\) as the only
Fermat exponent. Thus allowing b to grow, or allowing a mismatch
between the two carries, does not fix the original normalization.

## Round 2: move between Farey chambers, not only within one

In any marked positive Gaussian seam the columns \((a,b),(c,e)\)
have determinant 1 and inner product U. Each positive elementary
shear replaces one slope by a weighted mediant and leaves the other
fixed, so all forward descendants stay in the ancestor interval.
The other elementary operation, changing one column while fixing
the other, fails even with signed coefficients at the next rung:
it keeps a nontrivial norm divisor of \(F_n\), while \(F_n\) and
\(F_{n+1}\) are coprime. Thus both columns must change.

The small factors are consistent with [Keller's factor table](https://homes.cerias.purdue.edu/~ssw/keller.html).
The replay independently verifies the complete prime decompositions
with exact order certificates and reconstructs the seams via the
Euclidean algorithm (Cornacchia):
\[
 F_5:\ (4/25,\ 409/2556),\qquad
 F_6:\ (89/516,\ 1394180/8083111).
\]
The first pair is strictly below \(1/6\), the second above it.
The other positive placement of each proper split, obtained by
reflecting and swapping the columns, gives the reciprocal interval.
These are the only possibilities in the positive quadrant, since each
number has exactly two prime factors and conjugates are already
separated by \(U+i\). The reciprocal intervals are also disjoint.
Thus no positive-shear continuation from either Euler chamber reaches
either chamber of the actual next split. In Stern–Brocot terms the
low cones must backtrack to the parent of the \(1/6\) split, at least.
This is a physical routing obstruction, not an inference that later
numbers cannot be factored.

## Round 3: replace the pinned slope by a two-view energy

Work modulo \(\gamma=U+i\) in \(\mathbb Z[i]\) (the quotient is
\(\mathbb Z/N\), by \(i\mapsto-U\)). A sign selector is a pair
\(\alpha,\beta\in\mathbb Z[i]\) with \(\beta\) a unit and
\(\alpha^2=\beta^2\bmod\gamma\), but
\(\alpha\ne\pm\beta\bmod\gamma\). Its cost is
\(E=|\alpha|^2+|\beta|^2\).
Each sign pattern partitions the full Gaussian prime powers of
\(\gamma=\pi\rho\), with nonunit coprime \(\pi,\rho\),
into \(\pi\mid\alpha-\beta\) and \(\rho\mid\alpha+\beta\).
Write p=norm(π), q=norm(ρ).

**Exact energy theorem:** for that partition the minimum is
\[
 E_{\min}=(p+q)/2.
\]
Indeed the parallelogram identity gives the lower bound using the two
divisibilities. For equality take \(\alpha-\beta=\pi\) and
\(\alpha+\beta=i\rho\). In \(\mathbb Z[i]/2\), the two odd-norm
unit classes are 1 and i, both square to 1; since \(U\) is even
and \(\pi\rho\equiv i\), we have \(\pi\equiv i\rho\bmod2\).
Thus the two halves really are integral. The resulting \(\beta\)
is coprime to \(\gamma\) on both sides by coprimality of \(\pi,\rho\).
For each ordered sign partition, exactly eight pairs achieve the
minimum: multiply each of the two differences by units and enforce
the parity constraint (four choices times two). Globally the minimum
comes from the closest coprime factor pair around \(\sqrt N\),
unique up to reversal, yielding 16 minimizing pairs.
The three independent exhaustive small checks include a repeated
prime-power example (325), so splitting a single prime power is
explicitly not counted as an allowed sign change.

On the Fermat factor coordinates this gives the exact arithmetic cost
\[
 E_{\min}=1+2^{2t-1}h.
\]
No special Euler angle is needed to read the carry. For F5, one
minimizing pair is \((-192+1276i,-217+1280i)\), with
\(E=3,350,529=1+2^{13}\cdot409\).
Equivalently, a signed theta series has a nonempty nontrivial part
exactly when the prime powers split; its first exponent measures
the most balanced split. The theta series does not itself prove
there is a nontrivial part.

## Round 4: the lowest carry layers are empty

The previous equations give \(r^2\equiv h\bmod D\), so \(h=1\bmod8\).
More strongly, **no odd square h can occur if \(h\le2^{t-3}\)**.
Write \(h=m^2\) and \(X=D/2\). The congruence forces
\(r=kX+\epsilon m\), \(\epsilon=\pm1,\ 0\le k\le h\), because
one factor of \((r-m)(r+m)\) has valuation 1 and the other
has valuation at least t−1 (or their product is zero).
Substitute into \(rs+h=2^{L-2t}\):
\[
 2^{L-3t+1}=k(2h-k)X+2\epsilon m(h-k).
\]
At k=0 the right side is a power of two only if m=1 and
\(L=3t\); at k=h it is one only if m=1 and \(L=4t-2\).
Neither is possible. For \(0<k<h\) the second summand has
valuation at most \(1+\lfloor\log_2 h\rfloor<t-1\),
so the sum has its valuation. But \(X\ge2m\) makes the positive
first term more than twice the second's magnitude, so the sum
exceeds that magnitude and cannot be a pure power of two with
the same valuation. In particular \(h=1,9\) are both out
at every possible composite rung \(n\ge5\), where \(t\ge7\).
The first not excluded by this argument is 17.

## What would move the proof

These four routes replace a fixed Gaussian coordinate with an exact
two-view energy and show where even the simplest dynamical
continuation must break. For the next construction, a candidate
should choose the signed sector first, then generate a pair whose
height reaches it; continuation confined to a positive matrix cone
is already ruled out by the first jump. A proof would have to force
a nontrivial signed sector (equivalently, a second primitive Fermat
circle point) for every \(n\ge5\). Neither the energy identity nor
the carry exclusions force existence, so exactly-five remains open.
