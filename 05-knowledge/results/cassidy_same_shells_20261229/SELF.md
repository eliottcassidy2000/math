# One Gaussian derivative identifies both arithmetic lists

**PROVED.** In an integral degree-two Euler product class, a single
scalar condition forces the coefficients on both sides of the
[mixed moment](../cassidy_concentration_20261229/MIXED.md) to equal
the actual disk multiplicities. Even the local determinants need
not be given in advance. The scalar admits a quantitative decoder.
The price is exponential precision in the last index to be read.

## The test

Take any multiplicative sequence $b$ with $b(1)=1$ and local series
$$
 \sum_{j\ge0} b(p^j)z^j=\frac{1}{1-u_p z+v_p z^2},
 \qquad u_p\in\{-2,-1,0,1,2\},\qquad v_p\in\{-1,0,1\}.
$$
Both parameters may vary independently from prime to prime.
The class includes the disk sequence
$b_*(n)=r_2(n)/4=\sum_{d\mid n}\chi_{-4}(d)$ by
[Gaussian factorization](../cassidy_tournament_20261229/MASK.md).
Its parameters are $u_p=1+\chi_{-4}(p)$ and $v_p=\chi_{-4}(p)$.

Use the origin with mass one and put
$$
 \Theta_b(y)=1+4\sum_{n\ge1} b(n)e^{-\pi ny},\qquad
 J(b)=\left.\frac{d}{ds}\left(e^{s/2}\Theta_b(e^s)\right)\right|_{s=0}.
$$
Then
$$
       \boxed{\,J(b)=0\ \Longleftrightarrow\
                     4b(n)=r_2(n)\text{ for all } n.\,}             \tag{1}
$$
In fact if $b,b'$ first differ at index $m$ then
$$
 c_m<|J(b)-J(b')|<9c_m,\qquad c_n=(2\pi n-1)e^{-\pi n}.             \tag{2}
$$
In particular two admissible lists having equal derivatives agree
everywhere. Vanishing selects the disk.

## Why one scalar suffices

For the disk, periodizing $e^{-\pi yx^2}$ gives Fourier coefficients
$y^{-1/2}e^{-\pi k^2/y}$. Evaluate at zero and square to obtain
$\Theta_{b_*}(y)=y^{-1}\Theta_{b_*}(1/y)$. Evenness in $s$ after
the displayed normalization gives $J(b_*)=0$.

For any list in the class the recurrence gives
$|b(p^j)|\le(1+\sqrt2)^j\le p^{3j/2}$ by induction, so
$|b(n)|\le n^{3/2}$. Termwise differentiation yields
$$
                   J(b)=\tfrac12-2\sum_{n\ge1} b(n)c_n.
$$
Only primes and squares of primes introduce new parameters. The
trace $u_p$ enters at $p$, and $b(p^2)=u_p^2-v_p$ determines the
determinant at $p^2$. All other values are determined at smaller
indices. In particular the first disagreement is an integer of
absolute value between one and four at a prime or a prime square.

Suppose two lists agree through $m-1$, with $m\ge2$. In
$m<n<2m$, every proper divisor is smaller than $m$. Thus any
disagreement there can only be at a prime or a prime square, and
its absolute value is at most four. For $n=m+j$ with $j\ge m$,
we instead have $2(m+j)^{3/2}\le4j^2$. Hence for all $j\ge1$,
$$
 |b(m+j)-b'(m+j)|\le4j^2,\qquad
 \frac{c_{m+j}}{c_m}\le (1+j)22^{-j}.
$$
The last bound uses $e^\pi>22$. The whole uncertain tail, divided
by $c_m$, costs at most
$$
        4\sum_{j\ge1}j^2(1+j)22^{-j}=\frac{30976}{64827}<\frac12.
$$
The leading disagreement therefore cannot be canceled. This proves
(2) and then (1).

## Finite reconstruction and the 160th moment

Suppose $J(b)$ is known with absolute error at most $c_L/25$ for
an integer $L\ge2$. Decode successive prime and prime-square sites
$m\le L$ in increasing order. Choose a reference list $b'$ retaining
all parameters determined so far and setting the rest to zero.
The nearest integer to
$$
                         \frac{J(b')-J(b)}{2c_m}
$$
is $b(m)-b'(m)$. Indeed the tail bound above applies even when the
two lists also agree at $m$. The input contributes at most $1/50$
to the error, since $c_m\ge c_L$. The sum $30976/64827+1/50$
is strictly below $1/2$, leaving room to evaluate the reference
derivative to absolute error $c_L/500$. This is a finite computation
by the explicit polynomial coefficient bound and geometric decay.
After recovering these parameters the entire prefix through $L$
is fixed.

For the spectral side at scale $M$ take $L=\lceil2M\rceil$ and
for disk jumps out to radius $4R$ take $L=\lceil16R^2\rceil$.
Applying (1) to both lists forces their exact equality, and the
finite-precision test can already force those two prefixes. In the
smooth convolution of the mixed proof, the remaining radii above
$4R$ have rapidly decreasing influence for $R/2\le t\le3R$ by
the Schwartz kernel and the polynomial growth bound.

**Boundary.** This is an arithmetic compatibility criterion. It
excludes any distinct spectral list satisfying the stated local
conditions and the Gaussian test, including an attempted version of
the [integer perturbation](../cassidy_concentration_20261229/INTEGER.md)
with those added requirements. It does not bound coherent phases
of the recovered sequence. A fixed number of digits in the scalar
cannot in general suffice at all scales, since changing a trace at
a late prime gives a different admissible list with derivative
difference below $9c_p$. The remaining 160th-moment estimate
needs quantitative cancellation for the disk itself.

## Finite replay

**FINITE-EXACT.** The [interval decoder](self.py) starts from
$J=0$ with all parameters unknown. It uses rational alternating
series for $\pi=16\arctan(1/5)-4\arctan(1/239)$ and outward
rounding on a $10^{-250}$ grid. Each reference sum ends at
$2L=320$, with tail bounded by a geometric series. Every quotient
interval is checked to lie strictly inside the corresponding
nearest-integer cell. Only after decoding does the program count
lattice points directly. All 160 coefficients agree, including
the empty shells. Through that index the data determine 37 traces
and the five determinants at $2,3,5,7,11$.
Run `python3 -B self.py | diff -u self.out -` for the
[output](self.out). The cutoff 160 is a demonstration, independent
of the moment order.
