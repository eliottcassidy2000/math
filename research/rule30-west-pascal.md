# Zero initial west and a linear-width Fibonacci rank test

**PROVED.** The initial western half-line selects a quadratic
series multiplying the Rule 30 center. The resulting test of two
columns at coprime lags works at width one third of the number
of start dates. A second test uses products completely outside
the center, at width of order the square root of that number.
There is also a four-date obstruction for every proposed center
period. **OPEN** whether the actual products force a growing
center rank or infinitely many failures of the period test.

## The two series read from the orbit

Use \(x_{t+1}(j)=x_t(j-1)\oplus(x_t(j)\lor x_t(j+1))\),
\(x_0(j)=[j=0]\). In \(\mathbb F_2[[z]]\) identify each bit
stream with its ordinary generating series. Define
\[
 c_t=x_t(0),\quad B_t=c_tc_{t+1},\quad M_t=x_t(1)x_{t+1}(1),
 \quad W_{r,t}=x_t(-r)x_t(1-r)\quad(r\ge1).
\]
Use \(C\) for the center series. Products of series below mean
convolution unless the time indices are explicitly displayed.

Let \(L=z+O(z^2)\) solve \(zL^2+(1+z)L+z=0\).
Use \(U=1+z+zL=z/L\). The two readings are
\[
 H=1+zM+z\sum_{r\ge1} L^r W_r,\qquad
 G=1+zM+z\sum_{r\ge2} L^r W_r .
\]
The lower limit in \(G\) removes every product touching the center.
Every coefficient is a finite calculation. The exact identities are
\[
 \boxed{H=UC,\qquad G=(1+z)C+zLB.}                                \tag{1}
\]

The quadratic root \(zL\) is the one in
[THM-3471, Motzkin strip compiler](../01-canon/theorems/THM-3471-rule30-motzkin-strip-circuit-and-innovation-carry-spectrum.md),
following [THM-3468, radial Green fold](../01-canon/theorems/THM-3468-rule30-radial-green-fold-innovation-discrepancy-and-fixed-seed-carrier-boundaries.md).
Here we sum over the entire west and retain the initial boundary.
Write \(Y_r\) for the series at site \(-r\). At \(r\ge1\)
\[
 (L+L^{-1})Y_r=Y_{r-1}+Y_{r+1}+W_r
\]
since \(L+L^{-1}=(1+z)/z\) and \(Y_r(0)=0\).
Multiplying by \(L^r\) and summing cancels the interior terms
and gives \(Y_1+LC=\sum_{r\ge1}L^rW_r\). The center update
gives \(zY_1=(1+z)C+1+zM\) since
\(M_t=(1-c_t)x_t(1)\). Finally \(W_{1,t}=c_t(1-c_{t+1})\),
so \(W_1=C+B\). This proves (1).

For arbitrary initial western bits \(a_r\), keeping \(c_0=1\),
both right sides in (1) acquire the same term \(\sum_{r\ge1}a_rL^r\).
Its first nonzero coefficient is at the first nonzero western site
in distance order. Thus the initial condition discarded by the
[free-west construction](rule30-rank-barrier.md) is essential.

## Pascal recursion and the norm

With \(x=z/(1+z)\), iteration of \(L=x(1+L^2)\) gives
\[
 L=\sum_{j\ge1} x^{2^j-1},\qquad
 [z^n]L=\nu_2(n(n+1))\bmod2\quad(n\ge1).
\]
Indeed the summand contributes \(\binom{n-1}{2^j-2}\bmod2\).
By Lucas this is 1 exactly for \(n\equiv0,-1\bmod2^j\).
The word is not eventually periodic. At \(n=2^k\) the bit alternates
with \(k\), whereas at \(2^k+p\) it stabilizes for each fixed \(p>0\).
A rational series over a finite field has an eventually periodic
coefficient word by its finite recurrence. Thus \(zL,U\) are distinct
irrational conjugates.

For polynomials \(P,Q\) not both zero and either root \(V=zL,U\),
\[
 \operatorname{ord}_z(P+VQ)\le
 \deg\big(P^2+(1+z)PQ+z^2Q^2\big).                              \tag{2}
\]
Indeed the polynomial is the nonzero product with the conjugate,
whose order is nonnegative. In particular if \(\deg P,\deg Q<h\)
the order is at most \(2h\).

## Two-lag rank, with constants

For coprime lags \(a,b\ge1\) take \(l=a+b-1\), for example consecutive
Fibonacci numbers. Define the width-\(d\) matrix \(M_d(X)\) by rows
\[
   (X_{t+i}\oplus X_{t+i+h})_{0\le i<d},\quad
       h=a,b,\quad 0\le t<l-h .
\]
Put \(A=M_d(C),\ D=M_d(Y)\). Here \(Y\) denotes the selected reading
in the following table.

| Reading | Width condition for the horizontal relation theorem | For the vertical stack alone |
|---|---:|---:|
| \(H\) | \(l\ge3d\) | \(l\ge d+2\) |
| \(G\) | \(l\ge4d^2+d\) | \(l\ge d^2+2d+2\) |

Under the horizontal condition all relations \(A\alpha+D\beta=0\),
viewed as polynomial pairs, lie in a single rational direction.
Consequently any relation with \(\beta\ne0\) implies
\(\operatorname{rank}A=d\). Otherwise
\(\operatorname{rank}A=\operatorname{rank}[A\ D]-d\).
The vertical stack has rank \(d\) under its own condition.
These improve the available width when using the new readings in
place of the local product bit of [the two-lag method](rule30-rank-fibonacci.md).
Computing either new reading uses a growing part of the orbit.

**Proof.** The lag edges connect \(0,\ldots,l-1\) by deleting one
vertex of the step-\(a\) cycle modulo \(a+b\). Hence a relation makes
the filtered combination constant on those \(l\) starts.
Write \(A_0,B_0\) for the two coefficient polynomials in **reversed**
order, with coefficient \(\alpha_i,\beta_i\) at degree \(d-1-i\).
With \(N=l+d-1\) this gives
\[
       (1+z)(A_0 C+B_0 Y)=P\pmod {z^N},\qquad \deg P<d,           \tag{3}
\]
by differencing the constant interval.

For \(Y=H\), substitute \(UC\). For a nonzero relation \(P\ne0\)
by (2), since \(N>2d\) and \((1+z)C\) is a unit. Two relations
would give
\[
    P'(A_0+UB_0)+P(A'_0+UB'_0)=0\pmod {z^N}.
\]
Both polynomial coefficients have degree at most \(2d-2\).
Now \(N>4d-2\) forces them both zero by (2). This proves proportionality.
For the vertical stack a nonzero common kernel vector gives (3)
separately with \((A_0,0)\) and \((0,A_0)\). The two right sides
satisfy \(P'+UP=0\bmod z^N\), impossible already for \(N>2d\).

**Boundary control.** The universal \(H\) threshold cannot simply
be lowered to \(l=3d-1\). At \(d=3,\ l=8\), use the formal unit word
\(C=1101100101\) in chronological order. Then \(H=1001101011\)
to the same length. With \(S\) forward shift, \((1+S)C+S^2 H\)
is zero on all eight starts and \(S^2 C+H\) is one there. These
give relations of determinant \(1+S+S^4\), for example at lags
4 and 5. This formal word tests only the
series mechanism.

For \(Y=G\), suppose two relations have nonzero determinant
\(\Delta=A_0B'_0+A'_0B_0\). Eliminate each series in (3) and divide
out \(z^v\), \(v=\operatorname{ord}_z\Delta\). With \(e=2d-1-v\ge1\)
this gives
\[
 C=P_1/Q,\qquad G=P_2/Q\pmod {z^{N-v}},\qquad
 Q(0)=1,\quad\deg Q\le e,\quad\deg P_i<e.
\]
Here \(Q=(1+z)\Delta/z^v\). For a common vertical kernel vector
the same conclusion follows directly from the separate equations,
with \(v=\operatorname{ord}_z A_0,\ e=d-v\).

An order-\(e\) linear recurrence for the extension \(P_1/Q\) gives
an order at most \(b'=e(e+1)/2\) recurrence for its adjacent bit
products. Indeed track all quadratic monomials in the \(e\)-component
linear state, including squares. The next vector is linear in these
monomials and the desired product is a linear functional of them.
Hence \(B=R/T\bmod z^{N-v-1}\) with \(\deg R<b',\ \deg T\le b'\),
\(T(0)=1\) and \(R(0)=1\) since \(c_0=c_1=1\).
By (1),
\[
       T(P_2+(1+z)P_1)+zL RQ=0\bmod z^{N-v}.
\]
The rational part has degree at most \(e+b'\), the coefficient of
\(zL\) has degree less than \(e+b'\) and is nonzero. By (2)
\[
                       N-v\le 2(e+b')=e^2+3e.
\]
Horizontally \(N-v=l-d+e\), \(e\le2d-1\). Vertically
\(N-v=l-1+e\), \(e\le d\). The respective table thresholds contradict
these bounds. Finally a pure center relation and any relation with
nonzero second component are independent, giving the rank conclusions.

## Dyadic block ranks

Let \(r(X)\) be the binary rank of the matrix
\(X_{wb+a}\), \(0\le a<w=2^h,\ 0\le b<B_0\), including block zero.
Then
\[
                      r(C)/4\le r(H)\le 4r(C).
\]
Both \(U\) and \(1/U=L/z\) have rank at most two. In \(U\)
only low addresses 0 and 1 can vary with the block, and those two
rows are identical. In \(L/z\) these are the last two addresses,
by the same valuation formula. Width one is trivial. For a convolution
the rank is at most twice the product of the input ranks. Expand
each operand into separable low and high factors, and split the low
index addition according to its single carry bit. Each factor pair
then contributes at most two separable terms. Apply in both directions.
This argument concerns prefixes, as earlier blocks can affect later
ones under convolution. It gives no comparison for one isolated late
block or for effective ranks of sign matrices.

## Four dates that must give one

Assume the center has period \(p\) from \(T\), and put \(Q=1+z^p\).
For \(Y=H\) use \(X=C\), and for \(Y=G\) use \(X=B\). Then
\[
 QY=(1+z)QC+zL R,\qquad R=QX,\quad \deg R,\deg QC<T+p .
\]
For \(D=2^k\), \(D>T+p+|j|+2\), we obtain
\[
    (QY)_{2D+j}\oplus(QY)_{D+j}=[z^j]\,(1+z)R.                   \tag{4}
\]
Use zero for negative coefficients. In the range of offsets needed
here, the two terms of \(L\) at \(D+s,2D+s\) agree except at
\(s=-1,0\), where their XOR is one. This follows by comparing
the valuations of \(D+s,D+s+1\) with those of \(2D+s,2D+s+1\).
The same argument works at any two positive dates of valuations
\(k\) and \(k+1\), including \(F_{6\cdot 2^i},F_{6\cdot 2^{i+1}}\)
for \(k=i+3\). Indeed \(F_6=8\), and
\(F_{2n}=F_n(2F_{n+1}-F_n)\) gains one factor of two at each
doubling, since \(4\mid F_n\) and \(F_{n+1}\) is odd.

Take \(p_k=\lfloor\sqrt{k}\rfloor!\). Every fixed period divides
all sufficiently late \(p_k\), and \(\log p_k=o(k)\). For \(j=0\)
the right side of (4) equals 1. Thus for **each** of \(H,G\),
infinitely many zeros in
\[
       Y_D\oplus Y_{D-p_k}\oplus Y_{2D}\oplus Y_{2D-p_k}
\]
would prove nonperiodicity of the center. No such infinitude is known.

## Exact checks

The [checker](../04-computation/experiments/eight_rule30_west_pascal.py)
tests (1) directly on 512 singleton dates and a 16-date calculation
with each of 63 nonzero initial western words of width six.
It also checks the \(H\) rank mechanism on 17,476 arbitrary binary
words with constant coefficient one for \(d=1,\ldots,4\) and
\(l=3d\), and tests (4) on 62 eventually periodic controls.

**FINITE-EXACT.** At lags 144 and 233 the actual two-lag horizontal
ranks are 250 at width 125 for \(H\) and 18 at width 9 for \(G\).
On [the existing center data](rule30-eight-center.md), evaluating
(1) at the needed dates gives zero outcomes in the four-date test
for the following \(k\) among 2 through 21.

* \(H\) at \(2,9,13,14,17\).
* \(G\) at \(2,5,6,8,10,11,14,17,18,19,20,21\).

These dates test the formulas and do not bound an unknown onset.

    d=$(mktemp -d)
    c++ -O3 -std=c++17 -march=native 04-computation/experiments/eight_rule30.cpp -o "$d/center"
    "$d/center" 8388608 "$d/bits"
    python3 -B 04-computation/experiments/eight_rule30_west_pascal.py "$d/bits"
    python3 -OB 04-computation/experiments/eight_rule30_west_pascal.py "$d/bits"

The SHA-256 of the recorded standard output is
`a9770c23f437da233046a576ebf381b8713c329d327fadc8c48a9224e350bf71`.
