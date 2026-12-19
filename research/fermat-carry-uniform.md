# Uniform near balance at the prescribed Fermat carry time

**PROVED.** Put \(n\ge 3,\ k=2^n,\ Q=2^k,\ P=Q+1\), and
\[
          H=\langle 2\rangle\bmod P,\qquad J=1+2^{k/2},
                 \qquad L=Q/(4k).
\]
For \(1\le r<P\) put \(h(r)=\operatorname{popcount}(r-1)\bmod2\).
Take the minimum signed binary weight \(w(r)\) modulo \(P\).
At the **prescribed time** \(L\) compare
\[
  V_s(r)=\bigoplus_{j=0}^{s-1}(w(3^j r)\bmod2),\qquad
  B_s(r)=V_s(r)\oplus h(r)\oplus h(Jr).
\]
The [Rule 90 carry formula](fermat-rule90-tripling.md) gives
\(V_{2s}(r)=V_s(r)\oplus V_s(3^s r)\) and
\(B_s(r)=h(3^s r)\oplus h(Jr)\). There is no return time to
compute in the following test. Write \(\pi_s\) for the fraction
of the \(Q\) nonzero starts with \(B_s(r)=1\).

* If \(P\) is prime, \(B_L\) is constant.
* If \(P\) is composite, for **every** \(s\ge0\), including \(L\),
  \[
                 |2\pi_s-1|\le 270/\sqrt{k}.                  \tag{1}
  \]
  Consequently for \(n\ge33\) each bit occurs at more than
  **49.85 percent** of starts, including if restricted to units.

Unconditionally, (1) holds whenever \(s\not\equiv L\pmod{2L}\).
This includes **every** proper dyadic stage leading to \(L\),
as well as every time strictly between 0 and \(3L\) apart from \(L\).
Indeed at a prime the first rotation return is \(2L\) and
\(3^L\in JH\), so the only exceptional times are exactly that
congruence class. At \(L\) there is a dichotomy between constancy
and near balance. A nonconstant result is equivalent to
[rank deficiency](fermat-carry-moment-ranks.md). **OPEN** is
proving that variation actually occurs at every remaining index.
The proof does not assume that the unknown half-return multiplier
has a complicated digit expansion.

The [earlier correlation result](fermat-carry-correlation.md)
gave a fixed positive fraction at \(L\). The
[paired-lag argument](fermat-carry-paired-correlation.md)
gave near balance at half the **first** return, which can be
much earlier. Here the extra step is a variance estimate uniform
over all unit multipliers, including those with many short digit
relations. The example \(a=13\) is the extremal lag for the
earlier additive separation. There is no need to assume it or
any other short multiplier is absent.

## 1. Rotating one difference against all the others

For a nonzero residue \(a\) define, on the group of indices
\(\mathbb Z/(2k)\),
\[
          d_j=(2^j-1)a,\qquad w=w(a),\qquad
          E_t=\{j:w(d_j)\le t\}.
\]
We use \(w(0)=0\). The following bound holds even for nonunits:
\[
                    |E_t|\le 1+24t^2\qquad(0\le t<w).          \tag{2}
\]
A bound linear in the ambient width would not suffice below.

Indeed \(E_t\) is symmetric, contains zero, and
\(w(d_{j+l})\le w(d_j)+w(d_l)\).
If \(E_t\ne\{0\}\), the subgroup it generates contains the
half-turn \(k\), since \(2k\) is a power of two. But
\(w(d_k)=w(-2a)=w>t\). On a walk from 0 to \(k\) with steps in
\(E_t\), let \(b\) be the first index outside \(E_t\). Then
\(t<w(d_b)\le 2t\). For every \(j\in E_t\) we have
\[
              (2^j-1)d_b=(2^b-1)d_j,\qquad
                     w((2^j-1)d_b)\le 2t.                     \tag{3}
\]
Take a shortest cyclically nonadjacent signed word for \(d_b\).
Such a word exists by the
[carry construction and minimality proof](fermat-rule90-tripling.md#1-a-weight-formula-for-every-nonzero-residue).
If its support and the support rotated by \(j\) are at circular
distance at least two modulo \(k\), their signed difference is
itself cyclically nonadjacent, hence has weight \(2w(d_b)>2t\).
Thus some pair of support sites is at distance zero or one
after rotation. Each ordered pair allows at most three shifts
modulo \(k\), hence at most six modulo \(2k\).

This gives at most \(6(2t)^2\) shifts whenever the walk is
needed, proving (2). The cyclic wrap at \(k\) flips a sign,
which is why we count both lifts of each possible shift.

## 2. Averaging at the dyadic lags

Write \(f(0)=0,\ f(r)=(-1)^{h(r)}\) otherwise. Use the real
inner product on the ring with sum divided by \(Q\).
In particular \(\|f\|_2=1\). Set
\[
    c(d)=Q^{-1}\sum_{x\bmod P}f(x)f(x+d),\qquad
    M(t)=\min(1,2^{1-\lfloor t/3\rfloor}).
\]
We have \(c(0)=1,\ c(2d)=c(d)=c(-d)\) since \(f(2x)=-f(x)\).
We use two proved bounds:
\[
 \begin{aligned}
 |c(d)|&\le M(w(d)),\\
 c(d)&\ge -(Q+14)/(6Q) \qquad (d\ne0,\ d\notin H).
 \end{aligned}                                                  \tag{4}
\]
The first is the [three-factor contraction](fermat-carry-paired-correlation.md#a-general-bound-by-two-digit-differences)
together with Cauchy–Schwarz. The second is the
[sharp additive gap](fermat-carry-correlation.md#why-the-separation-is-quantitative).
Both refer to shifts of the input, whereas (1) concerns dilation.

Average translations by all powers of two:
\[
           Tg(x)=\frac1{2k}\sum_{j=0}^{2k-1}g(x+2^j).
\]
It is self-adjoint because \(2^k=-1\). For any unit \(a\) and
any translate \(b\), let \(g(x)=f(ax+b)\). Expanding the square
and using rotation invariance of \(c\) gives
\[
  \|(T-c(a))g\|_2^2=
       \frac1{2k}\sum_{j=0}^{2k-1}\big(c(d_j)-c(a)^2\big).       \tag{5}
\]
Indeed the cross terms in \(\|Tg\|^2\) use
\(c(a(2^j-2^i))=c(d_{j-i})\), and
\(\langle Tg,g\rangle=c(a)\).

First sum the terms of (5) before division for \(w(d_j)<w\).
Their sum is at most
\[
     \sum_{t\ge0}(M(t)-M(t+1))(1+24t^2)=1969.                  \tag{6}
\]
For every \(t\) the number of indices in this part with
\(w(d_j)\le t\) is bounded by (2), using \(w-1\) if \(t\ge w\).
This proves the summation bound by telescoping. The differences
are supported at \(t=3h-1,\ h\ge2\) with weights \(2^{1-h}\).
Under these weights the mean and variance of \(h\) are 3 and 2,
so the second moment of \(t\) is 82.

## 3. Separating carries when the two supports are far apart

Fix a cyclically nonadjacent representation of \(a\) with
support \(S\) of size \(w\). Let \(s_j\) be the least circular
distance modulo \(k\) between \(S\) and \(S+j\). For each
distance at most \(4w^2\) indices \(j\bmod 2k\) can realize it.
We claim
\[
                |c(d_j)-c(a)^2|\le16w\,2^{-s_j}.              \tag{7}
\]
For distance zero this is trivial. Otherwise color the sites of
the two signed addends \(-a\) and \(2^ja\) by their addend.
Rotate the two together so that a change of color occurs before
the first occupied bit, at position zero. Rotating the addends
preserves all three autocorrelations, and the signs of digits
that wrap are adjusted. Split the \(k\) bits into blocks starting
at the first occupied position of each new color. Each block
contains digits of only one addend, and its last digit lies at
least \(s_j\) positions before the next block's first position,
including at the final seam.

For a uniform nonzero \(x\), the bits of \(x-1\) are independent
and fair. In a block of length \(l\) the local signed increment
has absolute value less than \(2^{l-s_j+1}\). Add it to the
independent block modulo \(2^l\). The probability this operation
would need a carry or borrow across the block boundary in ordinary
addition is at most \(2^{1-s_j}\). When no such event occurs,
the local changes give exactly the sign ratio \(f(x)f(x+d_j)\).
Indeed the resulting integer for the bits is in \([0,Q-1]\)
and therefore gives a nonzero residue after adding one.

The product of local sign ratios factors in expectation into the
two colors by independence. For the two-color sum, replacing
the exact expectation by the block expectation costs at most
twice the sum of the boundary probabilities. For the two
individual addends, the errors in their product are bounded by
the sum of the errors for each color, with the same total bound.
There are at most \(2w\) blocks. This gives (7), including the
possibility that an actual modular shift lands at zero.

For \(w(d_j)\ge w\), each summand in (5) is also bounded above
by \(M(w)\). Use this up to distance \(w\) and (7) beyond.
Before division the sum over this part is at most
\[
       4w^2\big((w+1)M(w)+16w\,2^{-w}\big)<1500 .              \tag{8}
\]
For \(1\le w\le14\) the maximum is \(1493.59375\) at 11.
From \(w\ge12\) increasing by three decreases both terms,
since \((1+3/w)^3/2<1\). Combining (5)–(8) gives
\[
                         \|(T-c(a))g\|_2<42/\sqrt k.            \tag{9}
\]

## 4. Back to the actual clock

The [fair-bit carry estimate, (3)](fermat-carry-paired-correlation.md)
gives \(\|(T+1/3)f\|_2\le k^{-1/2}+5/k+Q^{-1/2}\).
There the operator averages only the first \(k\) shifts.
The other half is its adjoint and has the same centered norm
on \(f\) by commutation of translations. Hence the bound
holds for their average and is at most \(2/\sqrt k\) for \(k\ge64\).
For \(a\notin H\), self-adjointness and (4) now give
\[
 \frac{Q-14}{6Q} |\langle f,g\rangle|
 \le |(c(a)+1/3)\langle f,g\rangle|
 \le \|(T+1/3)f\|_2+\|(T-c(a))g\|_2
 \le 44/\sqrt k.
\]
In particular \(|\langle f,g\rangle|\le270/\sqrt k\), uniformly
in \(a\notin H\) invertible and \(b\) arbitrary. This last bound
is trivial at \(k<64\).

Take \(a=3^s/J,\ b=0\) after the change of variable \(x=Jr\).
Then \(\langle f,g\rangle=1-2\pi_s\). At a prime
\(3^L\in JH\) by the [exact two-term target](fermat-double-sign.md).
At a composite the [Jacobi obstruction](fermat-early-pepin.md#5-all-orbit-intersections-including-the-collatz-branch)
keeps \(3^s\) outside \(JH\) for every \(s\), proving (1).
There is no assumption about where the first return lies.

To restrict to units, the distinct prime divisors of \(P\)
are all 1 modulo \(2k\) by the order of 2, so the \(j\)-th
smallest is at least \(1+2kj\). There are fewer than \(k\) of
them by size. A union bound on multiples gives a nonunit
fraction among nonzero starts at most \((1+\log k)/(2k)\).
Conditioning on the units changes either probability by at most
this amount. With \(k\ge2^{33}\),
\(135/\sqrt k+(1+\log k)/(2k)<0.0015\).

In particular (1) holds simultaneously down the entire dyadic
recursion to \(L\) at a composite. The translated Collatz update
on \(z-1\) multiplies by \(3/4\), leaving the test unchanged
since \(h(4r)=h(r)\). On the
[Pythagorean spine](fermat-spine-twins.md), any \(P\) consecutive
odd legs visit each residue once. The bound still averages over
starts, and the distinguished start need not behave typically.
For instance when \(s=0\) the two bits are exactly balanced at
every index by the action of \(J\), including the prime indices.
Balance at an earlier time cannot simply be propagated up to \(L\).

## Finite controls

**FINITE-EXACT.** Run the [checker](../04-computation/experiments/fermat_carry_uniform.py)
beside the [transfer computation](../04-computation/experiments/fermat_carry_correlation.py).

    python3 -B 04-computation/experiments/fermat_carry_uniform.py
    python3 -OB 04-computation/experiments/fermat_carry_uniform.py

At \(k=8\) a breadth-first search checks the weights against the
carry formula, and direct shifted sums check the operator norm
identity for every unit multiplier with translate 19. At \(k=8,16\)
the program checks the lag counts, separated-support equality
and covariance bounds for every nonzero multiplier. Respectively
928 and 654,400 ordered choices of multiplier and nonzero index
have lag weight **below** the original weight. This rules out
a pointwise replacement of the counting argument.

At widths \(32,64,128,256,512\) it checks all indices of 20, 18,
18, 18 and 18 multipliers, including 13, the actual normalized
multiplier at the prescribed time, inverse 3, near-periodic
inputs, six fixed-seed draws per width and the two prime divisors
at width 32. The examples with nonunits test (2), (7) and the
lag sum bounds only. The proof of (5) for the translated function
uses a unit. All numerical constants are checked with integers or
rational numbers. No residue of \(3^L\) at \(n=33\) was evaluated.
