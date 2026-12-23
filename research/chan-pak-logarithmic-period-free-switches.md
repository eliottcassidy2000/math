# A logarithmic suffix for ordinary one-arc switches at every modulus

**PROVED.** Let \(M\ge1\) and let \(R\bmod M\) contain an odd integer.
There is a width \(K=O(\log(2M))\) independent of \(R\). Put \(P=2^K\).
Take **any** complete cell
\[
 a=Pu+v,\quad b=Pw+P-1-v,\qquad 0\le v<P,\quad u,w\ge1.
\]
The sum \(s=a+b\) is fixed. Then some \(v\) **with no consecutive
ones** gives two strong tournaments in the six-site construction
differing by one arc with ordinary path counts \(L,L+2\) and
\(L\equiv R\bmod M\) if and only if the following condition holds.
When \(29\mid M\), the quadratic
\[
       111+353s-66x+1280x(s-x)=R\pmod{29}                 \tag{Q}
\]
must have a root. Otherwise there is no condition. A convenient
sufficient choice is \(111+353s\equiv R\bmod29\), using \(x=0\).
Only \(v\) has the run restriction. Its complement has no consecutive
zeros. The higher digits can be arbitrary.

The [packed period wheel](chan-pak-packed-period-wheel.md) used width
depending on the order of two modulo the odd part. The
[Zeckendorf moment estimate](chan-pak-short-run-addresses-and-quotients.md)
removes that dependence. Its two moments must first be changed to
incorporate the product \(ab\). The resulting map loses a factor of
29, and the original moments already lose a factor of three. Separate
short words repair the two projections.

## What the arc flip keeps

In the [six-site construction](../05-knowledge/results/chanpak_literal_square_shells_20261128/README.md)
use the even flank addresses \(2a,2b\). For odd sum the smaller count is
\[
 L=140+1280ab+287a+353b+29(f(a)+f(b)),
 \quad f(0)=0,\quad f(2y+d)=f(y)+(1-d)(y+[y\text{ odd}])
\]
at positive input, \(d=0,1\). This proves necessity of (Q) by setting
\(x=a\bmod29\). Exactly 15 of 29 classes occur for each sum modulo
29 by completing the square and the sufficiency proof below. Index
bits of \(v\) from zero at the right. By the packed wheel identity,
the variable part of the two \(f\)'s, with top bit fixed, is
\[
 (w-u)\operatorname{rev}_K(v)+g(v),\quad
 g(v)=\sum_{i<j}(2^{j-i-1}+[j=i+1])(v_i+v_j-2v_iv_j).
\]
Reversal pads to \(K\) bits. In particular the mixed coefficient
of \(L\) at \(i<j-1\) is
\[
                       -29\cdot 2^{j-i}-2560\cdot 2^{i+j}.       \tag{1}
\]
Keeping just the product or just the two \(f\)'s changes this
coefficient. Our proof keeps all three terms.

Write \(M=2^e m\) with \(m\) odd and put \(B=2^{\max(e-2,0)}\),
\(g_0=\gcd(87,m)\). Separate all the blocks below by \(e+3\) zero
bits, with the same padding at both ends of the interior. Reserve the
bottom two and top two bits outside it. Set the top two and bit one
to zero. Fix bit zero for \(L\equiv R\bmod4\) if \(e\ge2\), and set
it to zero otherwise. Indeed \(g(v)\equiv2(v_1\mathbin{\rm xor}
v_{K-2})\bmod4\) by telescoping the first two distances. Reversal
is fixed modulo four, and the linear coefficient \(287-353\)
is two modulo four. Oddness handles \(e<2\). All other blocks
preserve this choice. Their variable contributions add independently
modulo \(2^e\) by (1).

## The exceptional characters

Use independent random bits unless a setting is explicitly tied.

* At each end of the interior put the \(36d\)-site register from
  [the packed wheel](chan-pak-packed-period-wheel.md), now used
  **only** at modulus \(2^e\cdot87\). Take \(d\) the least positive
  multiple of 28 at least \(3e+16\), \(n=\log_2 B\), marker
  \(p=e+n+5\). Choose each register input uniformly in \([0,B)\).
  Relative to zero it adds \(348X\bmod 2^e\cdot87\) for input \(X\).
  Indeed \(2^{28}=1\bmod87\), and the cited cancellations use only
  that period and the padding. Thus its output is uniform among the
  \(B\) eligible dyadic values, without changing anything modulo 87.
  For \(B=1\) use blanks. In a row, possible paired sites are at
  \(j,j+1\), with exactly one chosen when both occur. Consecutive
  such pairs start at least three apart and a marker is at least
  two sites from the nearest variable one. The registers have no 11.
* Use five free sites at offsets \(0,29,58,87,116\) in a separate
  block. If \(29\mid m\), their weights modulo 29 are a common unit
  times \(1,2,4,8,16\). Some setting enforces \(a=x\bmod29\)
  for the root in (Q) regardless of the other bits.
* In each of two further blocks put either nothing or the four ones
  at offsets \(0,3,14,17\), with equal chances. Both forward and
  reverse moments of these four sites vanish modulo 87 since
  \(2^{14}=-1\bmod29\) and \(2^3=-1\bmod3\). At an interior site
  the linear weight of \(g\) is \(2^i+2^{K-1-i}\). Its sum vanishes
  modulo 87 on the quartet, and all external mixed changes vanish
  modulo 87 by separation and the two moments. The internal change
  in \(g\bmod3\) is \(-\sum_{i<j}(-1)^i(-1)^j=2\) on these sites.
  Hence each quartet adds \(29\cdot2=1\bmod3\) to \(L\), preserving
  \(L\bmod29\).

Place the 128 ordinary random blocks below between the end registers,
with the three smaller exceptional blocks before the ordinary ones.
Even after fixing all ordinary blocks, the probability of meeting
both \(L\equiv R\bmod 2^e\) and \(L\equiv R\bmod g_0\) is at least
\(1/(128B)\). First fix the five sites, then the quartets, then
the dyadic input. The last step can use one register with the other
fixed. A quartet need not preserve all dyadic digits.

## The remaining characters

An ordinary block is 400 independent patterns from the Zeckendorf
estimate. A pattern of length \(4l(m)+2\), where
\(l(t)=3+\lfloor\log_4(5t)\rfloor\), has independent fair bits at
\(2j,2l(m)+1+2j\) for \(0\le j<l(m)\), others zero. All blocks
and joins avoid 11. Thus one explicit choice is
\[
 K=4+134(e+3)+72d+117+36+128\cdot400(4l(m)+2).
\]
There are 133 interior blocks and 134 spaces. This large upper bound
is for uniformity. One can omit the ordinary blocks when \(m\mid87\).

Take \(t\mid m,\ t\nmid87\), so \(t\ge5\). Write
\(p=\sum v_i2^i,\ q=\sum v_i2^{-i}\bmod t\) for one ordinary block
in global coordinates. The proof of (2) of the
[Zeckendorf estimate](chan-pak-short-run-addresses-and-quotients.md)
actually gives
\[
 \Pr((p,q)=(p',q'))\le
           t^{-2}\gcd(3,t)(1+1/128)^{6\ln t}
       \le t^{-2+3/64}\gcd(3,t).
\]
Here primes on variables denote independent copies. Retain the gcd
before the final weakening in that estimate.
Process blocks in **increasing** bit index. For
\[
                  A=-29q-2560p,\qquad C=p
\]
the interaction of a previous block with a later one is exactly
\(A_{\rm prev}C_{\rm later}\bmod t\) by (1). Each fiber of
\((p,q)\mapsto(A,C)\) has at most \(\gcd(29,t)\) elements.
Cauchy–Schwarz on fibers gives
\[
        t\Pr((A,C)=(A',C'))\le t^{-1+3/64}\gcd(87,t)
                                    \le t^{-1/8}.
\]
Indeed \(h=t/\gcd(87,t)\ge3\), and \(t\le87h\le h^{11/2}\)
since \(87^2<3^9\), while \(2/11-3/64>1/8\).

For a primitive character \(e_t(cx)=\exp(2\pi i cx/t)\) keep the
sum \(x\) of preceding \(A\)'s and the accumulated dyadic count
modulo \(2^e\). Fixed contributions can be assigned to the initial
state, with any fixed-bit interactions included in unary terms.
Let \(Z\) be the block's own integer contribution, including those
terms. Fourier transformation in the dyadic state gives matrices
\[
 K_{x,y}=\mathbb E[{\bf1}_{y=x+A}\,e_t(c(Z+xC))\,\rho(Z)]
\]
for dyadic characters \(\rho\). Use the trivial group when \(e=0\).
Squaring and summing over \(x\) at fixed \(y-x\) kills unequal
\(C\)'s. Hence each squared Frobenius norm is at most
\(t\Pr((A,C)=(A',C'))\). The full operator norm is therefore at
most \(t^{-1/16}\) on each ordinary block. Every other block has
norm at most one by averaging translations with unit phases.

After the first end register the character-weighted probability
vector has norm at most \(B^{-1/2}\), by summing absolute masses
over \(x\) at each dyadic state. Before the last end register, the
terminal vector for the dyadic target has at most \(tB\) nonzero
entries, each of magnitude at most \(1/B\), by dyadic uniformity.
Thus
\[
 \left|\mathbb E[{\bf1}_{L=R\bmod 2^e}e_t(c(L-R))]\right|
 \le B^{-1}\sqrt t\, t^{-8}.
\]
Inverting the odd part multiplies the desired probability by \(m\).
The characters of orders dividing \(g_0\) contribute together at
least \(g_0/(128B)\) by the exceptional-character calculation. All
others combined cost at most
\(B^{-1}\sum_{t\ge5}t^{-13/2}<1/(256B)\) by integral comparison.
Consequently the probability is positive. This proves the assertion
uniformly in both upper coordinates.

## Scope and reproduction

There are at most \(2\varphi^K\) possible no-11 suffixes, where
\(\varphi=(1+\sqrt5)/2\). At odd moduli coprime to 29 a single
cell covering every class requires \(K\ge\log_\varphi(M/2)\).
This makes logarithmic width optimal in order. Even an optimal such
cell can have length much greater than \(M\). The
[integer window](chan-pak-polylogarithmic-quotient-window.md)
uses the result without identifying a residue hit with a height hit.

**FINITE-EXACT.** The [checker](../04-computation/experiments/chan_pak_logarithmic_period_free_switches.py)
tests the suffix, the two exceptional controls and the odd moment
mechanism at smaller widths. The all-modulus argument is analytic.

    python3 -B 04-computation/experiments/chan_pak_logarithmic_period_free_switches.py
    python3 -OB 04-computation/experiments/chan_pak_logarithmic_period_free_switches.py
