# A prime seam must pay in every fixed dyadic valuation band of sufficient width

**PROVED using the fixed prime packet input below.** Consider the
\(6\to4\to3\to2\) branch at a hypothetical first nonbinary wall
time \(N\). With consecutive odd primes \(q_0=3,q_1=5,\ldots\),
put \(g_i=(q_{i+1}-q_i)/2\), \(A(t,i)=(D^tg)_i\) for adjacent
absolute differences, and \(W_t=A(t,0)\). Let \(u\) be the first
row of the three and \(s\) the last earlier wall one. Put
\(p=N-s\).

For **every fixed power of two** \(R\) there is a fixed power of
two \(M>R\) such that at every sufficiently late such failure,
some \(u\le t<s\) satisfies
\[
      A(t,p)\text{ odd},\qquad R\mid(t+1),\qquad M\nmid(t+1).       \tag{1}
\]
There is no bound on \(p\) or \(u\) beyond the branch conditions.
Consequently the number of distinct valuations \(v_2(t+1)\) with
an odd driver on these dates tends to infinity. So does the number
of odd payments into **positive even children** in column \(p-1\),
even with any prescribed fixed minimum separation between payments.
Both counts are at least a positive constant times \(\log^* N\)
for sufficiently large \(N\), without an assumption on zeros of an
L-function.

## Eliminating the entire unknown initial segment

Use binary prime labels \(f_i=(q_i-1)/2\bmod2\) and let
\(P_D(x)=\binom{x}{D}\bmod2\) for integers \(x\), taking zero for
\(D<0\). With \(\Delta=1+S\) over the binary field, where \(S\)
is forward shift, \(\Delta^{t+1}f_i=A(t,i)\bmod2\) wherever
defined. The even wall parities from \(s+1\) through \(N\) give a
Newton polynomial \(F\) of degree at most \(s+1\) agreeing with
\(f\) throughout \([0,N+1]\). Translate it as in
[the uniform entrance theorem](../05-knowledge/results/nim39_fraction_dynamics_20261210/GILBREATH-ALL-ENTRANCES.md):
\[
     F(i)=\sum_{D=0}^{s+1} c_D P_D(i-p),
 \qquad c_{t+1}=A(t,p)\bmod2\quad(0\le t\le s).
\]
Here \(c_{s+1}=1\). Negative arguments are permitted by the formal
power series for \((1+z)^x\), or by dyadic periodicity.

The actual four at row \(u-1\), say at column \(a\ge p\),
stayed free from row one. All its \(u\) input gaps are two modulo
four by [the free four argument](gilbreath-prime-entrance-tests.md#the-short-period-in-the-overlap).
Thus \(F\) is constant on \([a,a+u]\). Expand at \(a\), where
the coefficients of orders one through \(u\) vanish. By Vandermonde,
with \(x=i-a\) and \(y=a-p\),
\[
 F(i)=F(a)+\sum_{D=u+1}^{s+1}c_D
        \sum_{j=u+1}^{D} P_j(x)P_{D-j}(y).                        \tag{2}
\]
This step removes the uncontrolled low orders even when \(u\) is
much larger than all fixed scales used below.

## The partially summed block

Suppose every occupied order \(D>u\) either is not divisible by
\(R\) or is divisible by \(B\), where \(B>R\) is dyadic.
Take any dyadic \(R\le L\le B\). Write
\[
 x=x_1L+x_0,\quad 0\le x_0<L,\qquad u=UL+v,\quad0\le v<L.
\]
For each full block \(j=hL+r\) of the inner sum in (2), the
contribution is
\[
 P_h(x_1)\sum_{r=0}^{L-1}P_r(x_0)P_{D-hL-r}(y)
       =P_h(x_1) P_{D-hL}(x_0+y).                              \tag{3}
\]
This is Lucas followed by Vandermonde, since \(P_r(x_0)=0\) for
\(r\ge L\). The formula includes the final block by zero extension.
Lucas works also for \(x_1<0\), by factoring
\((1+z)^x=(1+z)^{x_0}(1+z^L)^{x_1}\) in the binary power series ring.

On any consecutive interval with \(x_1\) and
\(\lfloor(x_0+y)/L\rfloor\) fixed, restrict to
\(i\equiv p\pmod R\). Every full block is now constant. If
\(R\nmid D\), the final factor in (3) vanishes because
\(x_0+y\equiv0\pmod R\). Otherwise \(L\mid D\) and its low
Lucas factor is one.

There is just one incomplete lower block, \(h=U\). It vanishes
entirely if \(x_0\le v\), because only \(r>v\) are retained.
Alternatively if \(v<T\) for a power of two \(T\ge R\), it is a
full block minus terms with \(r\le v\). Each removed term depends
on \(i\) only through \(x_0\bmod T\) when \(x_1\) is fixed.
Thus on the same interval the whole sum is constant on
\(i\equiv p\pmod T\) if \(T\mid L\). These two ways to dispose
of the incomplete block are why one intermediate scale is needed.

## Choosing the scales

For every fixed length \(m\), all sufficiently large dyadic \(L\)
have the following property. Every consecutive interval of at least
\(L/4\) ranks in \([L,3L]\) contains a run of \(m\) consecutive
prime labels zero and a run of \(m\) consecutive prime labels one.
Indeed use the [fixed prime packets](gilbreath-three-decreases.md#fixed-depth-lemma-at-exponent-2140)
with modulus a fixed multiple of four and the two signs separately.
By the prime number theorem the prime-value span in each half of
the rank interval is \(\gg L\log L\), larger than the required fixed
constant times \((L\log L)^{21/40}\). No uniformity in \(m\) is used.

Choose a fixed dyadic \(T>R\) large enough that the property for
\(m=R\) holds at all \(L\ge T\). Then choose fixed dyadic
\(B>T\) large enough that it holds for \(m=T\) at \(L=B\).
Take \(N>3B\).

* If \(u\bmod B\ge T\), take \(L\) twice the largest power of
  two at most \(u\bmod B\). Then \(L\le B\) and \(v\ge L/2\).
  In \([L,3L]\) take a full aligned block with \(x_1\) constant.
  Use its first half so that \(x_0\le v\). Splitting where
  \(\lfloor(x_0+y)/L\rfloor\) changes leaves an interval of at
  least \(L/4\) ranks. Formula (2) is constant there on
  \(i\equiv p\pmod R\), contradicting the two opposite runs of
  length \(R\).
* Otherwise take \(L=B\), so \(v<T\). The same aligned block and
  split give an interval of at least \(L/4\) ranks with (2)
  constant on \(i\equiv p\pmod T\). Now use the two runs of
  length \(T\).

This proves (1) with \(M=B\) and \(t=s\) still allowed.
Apply it twice, with the second lower endpoint equal to the first
upper endpoint. The two divisibility bands are disjoint, so the
last coefficient can occur in at most one. This proves (1) as
stated with the second upper endpoint.

Finally iterate (1) any fixed number of times, starting with \(R\)
larger than the requested separation. All the resulting distinct
dates are separated by at least \(R\). Odd drivers toggle the
marker parity. Between and including any two such dates at least
one of the odd drivers meets an odd marker and therefore pays
oddly into a positive even child as in
[the seam ledger](gilbreath-seam-payments.md).
Pair the selected dates in increasing order. Payments from different
pairs are separated by at least \(R\). The proof does not place
these payments on the selected three.

## A lower bound with iterated logarithms

**PROVED using the growing prime packet input.** Write
\(\log^* N\) for the number of successive base-two logarithms
needed to reach a value at most one. The construction gives
\(\gg\log^* N\) distinct valuations in (1) and as many separated
odd payments for any fixed separation. We give no numerical
threshold.

For completeness, the rank-interval property used above holds for
\(m\le c\log\log L\) for some absolute \(c>0\).
Here is the specialization of the
[growing orientation packet proof](gilbreath-orientation-prime-packets.md#producing-many-packets-at-every-location)
that forces each reduced residue modulo four. Fix
\(\tau=3/4\) in that proof, \(X\) the left endpoint in prime
value, and write \(\ell=\log X\). Take
\[
 x=\lceil X/4\rceil,\quad H=\lfloor X^\tau/16\rfloor,\quad
 k=\lfloor\ell^{1/25}\rfloor,\qquad
 L_i(n)=4n+4r_i+b,\quad x\le n<x+H,
\]
where \(r_i\) are distinct primes in \((k,k^2]\) and \(b\) is
either one or three. These forms lie in \([X,X+X^\tau]\).
They are odd. At any odd prime up to \(k\), imposing
\(4n+b\equiv0\) makes every form nonzero. Larger primes
cannot exhaust all classes.

The same [short-interval estimate (1)](gilbreath-growing-depth-local-gcd.md#1-a-short-interval-estimate-for-the-sieve)
applies with lengths \(4H\) and moduli \(4q\), since the possible
excluded prime is eventually odd. Use the exponent \(v\) there and
\(0<\theta<\min(v,\tau)/2\) as in the packet proof.
Restricting \(n\) to a class modulo \(q\le x^\theta\) selects
a class modulo \(4q\), with normalizing factor
\(\varphi(4q)/\varphi(4)\). For reduced classes and the allowed
moduli the same summed error is \(O(X^\tau e^{-c'\ell^{1/4}})\)
after decreasing \(c'>0\) for the logarithmic cost of replacing
the integral by the unrestricted count for the form. That count is
asymptotic to \(4H/(\varphi(4)\ell)\). Thus density parameter
\(1/4\) still works. The integer errors sum to \(O(x^\theta)\),
\(k^2\log\ell=o(\ell^{1/4})\), the slope is fixed and
\(4r_i+b\le (\log x)/k^2\). The [consecutive clause of Maynard's theorem](https://compositio.nl/Content/prize2018_maynard.pdf#page=4)
used in the packet proof supplies
\(\gg H(\log x)^{-k}\exp(-Ck^5)\) choices, tending to infinity,
with \(\gg\log k\gg\log\log X\) consecutive primes in the
specified class. Use the two halves of the rank interval as before.

Consequently for sufficiently large dyadic \(R\) the intermediate
thresholds can be chosen as \(T=G(R)\) and \(B=G(T)\), where
\(G(z)\) rounds \(\exp(\exp(C_0 z))\) up to a power of two
and \(C_0\) is a sufficiently large fixed constant. Indeed
\(c\log\log L\ge z\) throughout \(L\ge G(z)\).
The doubled argument removing \(s+1\) takes \(M=G^{\circ4}(R)\)
and only requires \(N>3M\). Starting with a sufficiently large
fixed \(R\), each iteration adds a bounded amount to \(\log^* R\),
since \(G(z)\le 2^{2^{2^z}}\) for large \(z\).
Stop at the first upper endpoint at least \(N/3\).
The number of completed bands before this one is
\(\gg\log^* N\), as claimed.

## Checks

**FINITE-EXACT.** Run
`python3 -B 04-computation/experiments/gilbreath_seam_valuations.py`.
For single Newton orders \(u<D\le18\), \(0\le u,y\le8\),
\(-16\le x<16\) and widths 2, 4, 8, 16, the checker compares
the blocked formula with direct differencing of the interpolation
data using integer binomials. The 145,152 translations include
negative arguments. It checks 25,670 nontrivial constant-progression
groups at dyadic steps through eight and periods through sixteen
and finds 10,670 groups that change when an order inside the tested
band is allowed. These are checks of the finite algebra, independent
of the asymptotic prime input.
