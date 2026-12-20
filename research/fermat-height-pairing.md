# A two-by-two carry test anchored at three

**PROVED.** Let \(n\ge3,\ k=2^n,\ P=2^k+1,\ U=(\mathbb Z/P)^\times\).
Use every square start, record the height of each occupied chip pile,
and read one binary displacement change per doubling orbit. The
resulting matrix on multipliers has rank **exactly \(\omega(P)\)**
over \(\mathbb F_2(Y)\). This holds with repeated factors.

Fix both the first row and the first column at 3. At a prime every
two-by-two minor through this entry vanishes. At a composite at least
**one quarter** of the ordered unit pairs give a nonzero minor. Each
such pair produces a second independent null vector for the
[original one-round matrix](fermat-first-round-rank.md), without
using a prime factor in the construction. At squarefree moduli all
the calculations can be done with binary bits alone.

## The measured entries

Write \(H=\langle2\rangle\), \(h(0)=0\) and
\(h(x)=\operatorname{popcount}(x-1)\bmod2\) on the positive representatives.
Let \(\pi\) sum one value per nonzero \(H\)-orbit in characteristic
two, coefficient by coefficient on polynomials. For \(s,t\in U\), put
\[
 \begin{aligned}
 N_s(x)&=\#\{y:y^2=x\}+\#\{y: (s/4)y^2=x\},\\
 C_s(x)&=\begin{cases}Y^{N_s(x)}& N_s(x)>0,\\0&N_s(x)=0,\end{cases}\\
 F_{s,t}(x)&=(C_s(x)+C_1(x))\big(h(t^2x)+h(x)\big),\\
 B(s,t)&=\pi(F_{s,t}).
 \end{aligned}                                                 \tag{1}
\]
Count all residues \(y\), including zero. The two branches count
separately even when \(s=1\). No factorization is needed for these
definitions. Each read is invariant under doubling because 2 is a
square and \(h(2x)=h(x)+[x\ne0]\). Also \(F_{s,t}(0)=0\).
The choice \(s=3\) uses the original translated Collatz branch.
At \(t=3\) the last bit is the XOR of **two consecutive** signed
weight parities, by the [carry identity](fermat-rule90-tripling.md#1-a-weight-formula-for-every-nonzero-residue).
It is essential to vary the square displacement separately from
the choice of pile.

Write \(\eta_p(s)\) for the local nonsquare bit modulo \(p\).
For a prime power \(p^{e_p}\parallel P\) put
\[
 M_p=\prod_{l\ne p}l^{\lfloor e_l/2\rfloor},\qquad
 W_p(Y)=\sum_{0\le i<\lceil e_p/2\rceil} Y^{4M_p p^i},
\]
where \(l\) ranges over the other prime divisors. The central identity is
\[
                  \boxed{B(s,t)=\sum_{p\mid P}W_p(Y)
                               \eta_p(s)\eta_p(t).}             \tag{2}
\]
Every \(W_p\) is nonzero. In particular the apparent asymmetry
between the pile and the displacement in (1) disappears.

## Why only one active prime coordinate can contribute

Partition nonzero residues into strata by the set \(I\) of nonzero
prime-power coordinates, their local valuations \(v_p<e_p\), and
the quadratic signs of the leading units. All strata are stable
under doubling and multiplication by \(t^2\). Each \(C_s\) is
constant on each stratum by the [local root counts](fermat-half-square-kernel.md#three-reads-for-one-vector).

The parity of the displacement on one stratum is the sign bit of
multiplication by \(t^2\) there, by the block permutation argument
of the [two projections](fermat-carry-splitting.md#the-two-vectors-and-one-coefficient).
Every cycle has the same length, the order of \(t^2\) modulo
\(\prod_{p\in I}p^{e_p-v_p}\). Write \(h_p=v_2(p-1)\). The
stratum size has valuation \(\sum_{p\in I}(h_p-1)\), whereas
the cycle length has valuation at most \(\max_{p\in I}(h_p-1)\).
When \(|I|\ge2\) there are an even number of cycles and no
contribution. On a single axis \(p\) the sign bit is exactly
\(\eta_p(t)\). Indeed \(t^2\) has the full 2-part of the order
of the local square group exactly when \(t\) is a nonsquare,
and the stratum has even size.

On the \(p\)-axis odd valuations have no square starts. At valuation
\(2i<e_p\), an eligible sign gives \(2p^i M_p\) roots per branch.
If \(\eta_p(s)=0\) the two pile words in (1) agree. If
\(\eta_p(s)=1\), \(C_s\) takes the same value on both signs, so
its two contributions cancel. The reference \(C_1\) contributes
\(Y^{4p^i M_p}\) on the square sign alone. This proves (2).
It also shows exactly where discarding the height can lose information.
At \(Y=1\) the weight becomes \(\lceil e_p/2\rceil\bmod2\),
which vanishes already at \(e_p=3\).

At squarefree \(P\) all occupied pile heights are powers of two,
so evaluating at one is precisely the binary digit-parity read of
the [Nim counter](fermat-nim-counter.md) on these full starts.
Now \(B(s,t)/Y^4\) is the ordinary binary dot product of the
two local sign vectors. The test uses the change of the occupied
set under switching on the second branch.

## An anchored minor supplies a null vector

By CRT the sign vectors cover \(\mathbb F_2^r\) uniformly,
\(r=\omega(P)\). Thus (2) has rank \(r\). Moreover \(B(3,3)\)
is nonzero. The coefficient at
\(Y^{4\prod_p p^{\lfloor e_p/2\rfloor}}\) is
\(\sum_{p:e_p\text{ odd}}\eta_p(3)=1\) by the Jacobi sign of 3.

Set
\[
 \Delta(s,t)=B(3,3)B(s,t)+B(s,3)B(3,t).
\]
In sign coordinates the resulting bilinear form over
\(\mathbb F_2(Y)\) has rank \(r-1\), by elimination at the nonzero
pivot. Its left kernel is the line through the sign vector of 3.
Exactly two binary vectors lie on that line. For each remaining
first input at most half of the binary second inputs can lie
in the kernel of a nonzero linear functional, by flipping a
coordinate with nonzero coefficient. Consequently
\[
        \Pr_{s,t\in U}[\Delta(s,t)\ne0]\ \ge\
                        (1-2^{1-r})/2 .                       \tag{3}
\]
Equality holds at squarefree moduli because then every nonzero
functional is binary up to a common monomial.

For the actual vector, write \(a=1_{U^2\cup3U^2}\) for the original
unit-start row, and \(\delta\) for the impulse at zero. Form
\[
   V_{s,t}=(\delta+a)*
          \big(B(3,3)F_{s,t}+B(s,3)F_{3,t}\big),               \tag{4}
\]
with cyclic convolution in the spatial argument. Each coefficient
in \(Y\) belongs to \(\ker A\) because \(a*a=a\).
In fact
\[
                       \pi(V_{s,t})=\Delta(s,t).
\]
At a composite, \(\pi(a*F_{s,t})=\pi(a F_{s,t})=0\)
by the orbit intersection formula of the two projections and the
vanishing of every multi-coordinate stratum in the proof of (2).
The row \(a\) is supported on just such strata. At a prime both
sides vanish, since \(a=1_{\ne0}\) and the words being projected
have even weight coefficientwise. A nonzero coefficient of the
minor therefore selects a vector with odd orbit count, of degree
\(k-2\) on the bits of \(x-1\), independent of the constant word.

At squarefree \(P\), writing \(\lambda=(\eta_p(3))_p\),
\(v=(\eta_p(s))_p,\ w=(\eta_p(t))_p\), the binary test is
\[
                 \Delta(s,t)/Y^8
                 =\big(v+(v\cdot\lambda)\lambda\big)\cdot w.  \tag{5}
\]
Searching only diagonal pairs can lose every hit. When all
components of \(\lambda\) are one, (5) vanishes for \(w=v\)
because \(v\cdot v=v\cdot\lambda\). This is a real limitation
on general sign spaces of odd dimension at least three.
The [certified example at \(F_9\)](fermat-height-labels.md) realizes this case, with first mixed hit \((13,17)\).

## A deterministic small-label alternative

**PROVED using the [explicit character estimate](fermat-first-round-turns.md#explicit-bound-from-the-first-unknown-width).**
For \(n\ge33\) let \(X=P^{0.1317}\). At a composite one of the
following suffices.

1. A nonzero start squares to zero. It is divisible by
   \(\operatorname{rad}(P)\), so shifting by it gives a pair of
   equal columns of \(A\).
2. A prime label \(p\le X\) divides \(P\). The indicator of
   multiples of \(p\) is null since its Fourier support has
   orders dividing \(p\) and \(P\) has at least two distinct primes.
3. Two prime labels \(s,t\le X\) yield a nonzero anchored minor.

Indeed excluding the first case makes \(P\) squarefree. Excluding
the second leaves all prime factors above \(X\), so there are at
most seven. The sign vectors of prime labels up to \(X\), after
projection \(v\mapsto v+(v\cdot\lambda)\lambda\), span the entire
orthogonal complement of \(\lambda\). Otherwise a nonzero vector
\(w\) there annihilates them all, since \(\lambda\cdot\lambda=1\).
This \(w\) omits at least one coordinate because the all-ones
vector pairs oddly with \(\lambda\). Its quadratic character has
conductor \(D=\prod_{p:w_p=1}p\) with \(X<D<P/X\), and is one on
every prime up to \(X\).

This is exactly the contradiction in the cited estimate with at
most seven large prime factors instead of two. To specify the
constants, in that proof \(M\ge A/2\) still holds by deleting at most
\(7A/X\) integers. In the moment estimate replace \((2r_0)^2\)
by \((2r_0)^7\) in front of \(\sqrt D\), with \(r_0=8192\) the
moment parameter. It is still at most \((2r_0)^{r_0}\), so the
same final bound holds. The lower bound only uses that the character
is one on all these primes. This proves the spanning assertion.
The restricted dot product is nondegenerate, so among these
projected generators two have nonzero pairing whenever \(r\ge2\).
Equation (5) gives case 3.

The small-label statement concerns the branch and displacement
multipliers only. The pile counts still range over the whole ring.
No fast algorithm is asserted.

## Controls and remaining step

**FINITE-EXACT.** The [checker](../04-computation/experiments/fermat_height_pairing.py)
uses direct square counts on \(257,65537\) and auxiliary moduli
\(17\cdot97,\ 17^2\cdot41,\ 17\cdot41\cdot113,\ 17^3\cdot97\).
It checks every ordered pair of sign vectors with a chosen
representative of each, including the precise polynomial in (2).
On auxiliary rings the doubling orbits have even, possibly unequal
lengths, so it chooses a flipping height on each. This tests the sign
argument and the minor count, without invoking the equal-orbit
convolution identity there. The nonzero counts are \(0,0,4,4,24,4\)
out of \(4,4,16,16,64,16\) respectively.

At \(F_5\) the [full layer enumeration](../04-computation/experiments/fermat_five_weight_layers.cpp)
also computes (1) on the pair of labels 3 and 5 across all
67,108,864 orbits. The result is \(Y^4 I_2\). For the
[certified two-component examples](fermat-two-thirteens.md)
\(F_5,F_6,F_7,F_8\), (5) just reads the product of the nonsquare
bits at the component where 3 is a square. The least positive
diagonal labels are respectively **5, 5, 7, 29**.

    python3 -B 04-computation/experiments/fermat_height_pairing.py
    c++ -std=c++17 -O3 04-computation/experiments/fermat_five_weight_layers.cpp -o /tmp/fermat-five-layers
    /tmp/fermat-five-layers

**OPEN.** The [original rank question](fermat-one-round-synthesis.md)
asks for a second vector independently of a composite hypothesis.
Here the new task is to force the failure of rank one for (1),
or one of the first two elementary exits, at every unknown index.
Even a perfect binary balance in (3) depends on there being a
second sign coordinate. The distribution result alone cannot
force such a coordinate to exist.
