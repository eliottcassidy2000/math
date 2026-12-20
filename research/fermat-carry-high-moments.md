# A distribution law for three consecutive Fermat carry blocks

**PROVED conditional on the short orbit.** Put \(k=2^n\),
\(Q=2^k\), \(P=Q+1\), \(L=Q/(4k)\), \(n\ge3\). For a nonzero
residue \(r\) use its positive representative and put
\[
 h(r)=\operatorname{popcount}(r-1)\bmod2,\quad
 f(r)=(-1)^{h(r)},\quad f(0)=0.
\]
As in [Rule 90 tripling](fermat-rule90-tripling.md), \(V_t(r)\)
is the XOR of the minimum signed weights of \(3^i r\)
for \(0\le i<t\), reading each weight modulo two. Thus
\[
 (-1)^{V_t(r)}=f(r)f(3^t r),\qquad
 V_{2t}(r)=V_t(r)\oplus V_t(3^t r).
\]

Suppose \(3^L\) has order \(4k\), equivalently \(P\) is prime
by [the order dichotomy](fermat-two-orbit-carries.md).
Set \(t=L/2\) and \(y=3^t\). Among the \(Q\) actual starts
\(r=3^j\), \(0\le j<Q\), the joint distribution of
\[
         V_t(r),\qquad V_t(yr),\qquad V_t(y^2r)                 \tag{1}
\]
has **each** of its eight probabilities equal to
\[
            1/8 + O\big(\exp(-c(n/\log(2n))^2)\big)            \tag{2}
\]
for an absolute \(c>0\). This error decays faster than any
inverse power of the bit width \(k\). The fourth bit is
determined by the first three. The same conclusions hold with
any positive odd multiple of \(t\) in place of \(t\), uniformly.

Thus the collapse into exact alternation at length \(L\) would
come from a very nearly uniform distribution one level earlier
when counted over all phases. The three-block assertion uses
**sliding** starts on the actual tripling orbit. Sampling only
at the multiples of \(t\) instead yields at most eight patterns
along a single short cycle. The aggregate conclusion cannot
be applied to a selected phase.

## A high moment bound for dilation

For a unit \(a\) modulo \(P\), set
\(B=\min_{r\ne0}(w(r)+w(ar))\), where \(w\) is signed weight.
This part works also for composite \(P\). Use the inner product
with sum divided by \(Q\) on all residues. For
\(g(x)=f(ax+b)\exp(2\pi i l x/P)\), with any integers \(b,l\),
we have
\[
 |\langle f,g\rangle|\le6^m
 \left[(4/3)^m\sqrt{D+8m2^{-R}}+
 \sqrt{D+2^{1-\lfloor(B-2m)/3\rfloor}}\right],                \tag{3}
\]
where \(m\ge1\), \(R=16m\le k\), \(N=\lfloor k/R\rfloor\),
and \(D=(m^2/N)^m\). Large right sides may be replaced by one.
In particular, as \(k\to\infty\), if \(B\gg(n/\log(2n))^2\),
the right choice of \(m\) gives
\[
                |\langle f,g\rangle|
             \ll \exp(-c(n/\log(2n))^2).                      \tag{4}
\]

**Proof.** We separate the sampled shifts so that repeated use
of the same position is the only source of local dependence.
Write \(U_j\) for the average of translations by
\(\pm 2^{jR}\), \(0\le j<N\), and \(T=N^{-1}\sum_j U_j\).
All these operators commute and are self-adjoint.
On expanding any moment of order \(2m\) of the average, the
fraction of index tuples with no singleton index is at most
\(D\). They use at most \(m\) distinct indices. List \(m\)
indices with repetitions allowed, then select among them
in each of the \(2m\) places.

First consider \(\|(T+1/3)^m f\|_2^2\).
For a fixed tuple we evaluate
\(\langle f,\prod_{s=1}^{2m}(U_{j_s}+1/3) f\rangle\).
Its absolute value is bounded by \((4/3)^{2m}\).
Replace the translations by addition or subtraction of one
**within** the indicated \(R\)-bit block of \(x-1\), wrapping
that block alone. These act on the uniform \(Q\) nonzero
inputs. In each term of the expansion the difference between
the exact and local correlations is at most \(4m2^{-R}\).
Indeed with net increments \(a_j\) we have \(\sum|a_j|\le2m\).
The probability of crossing any block boundary is at most
\(\sum |a_j|2^{-R}\). Else the ordinary signed sum stays
in \([0,Q-1]\) on the bits and the two evaluations agree.
Possible landings at residue zero are covered by this error.

The local correlation factors over blocks. For a singleton
the factor is \(1/3\) plus the sign correlation under a unit
increment of an \(R\)-bit word. The latter differs from
\(-1/3\) by at most \(2^{1-R}\). Indeed on infinite independent
bits the initial run of ones has law \(2^{-s-1}\) at length
\(s\), and the increment changes the sign by \((-1)^{s+1}\).
The finite answer can differ only on the all-ones event.
The decrement correlation equals the increment correlation.
The other factors cost at most \(4/3\) per occurrence. Hence
\[
              \|(T+1/3)^m f\|_2^2
          \le (4/3)^{2m}(D+8m2^{-R}).                         \tag{5}
\]

For \(\|T^m g\|_2^2\) the exact expansion uses uncentered
translations. A tuple with a singleton gives a signed displacement
\(d=\sum_s\pm2^{j_sR}\ne0\pmod P\) for every choice of signs.
Indeed \(|d|\le2m\,2^{k-R}<P\), and if the ordinary sum were
zero, reduction in base \(2^R\) starting with the lowest digit
would force every net coefficient to vanish, since each has
magnitude at most \(2m<2^R\).
Now \(w(d)\le 2m\), so \(w(ad)\ge B-2m\). The additive phase
contributes a unit scalar and \(x\mapsto ax+b\) is bijective.
By the [three-factor contraction, equation (2)](fermat-carry-paired-correlation.md)
for additive shifts we get
\[
                 \|T^m g\|_2^2
       \le D+2^{1-\lfloor(B-2m)/3\rfloor}.                    \tag{6}
\]
Split the spectrum of \(T\) into \(|\lambda|\ge1/6\) and
its complement. On the former use (6) for the projection of
\(g\), on the latter use (5) for the projection of \(f\)
since \(|\lambda+1/3|\ge1/6\). Both functions have norm one.
Cauchy–Schwarz proves (3). For (4) take \(m\) the integer
part of a sufficiently small positive constant times
\((n/\log(2n))^2\), so that \(B\ge128m\) and
\(m^2/N\to0\). Each contribution after the prefactors then
decays exponentially in \(m\).

## The complete law of the three bits

At a prime the starts in (1) run once through all nonzero
residues by [the exact order of three](fermat-early-pepin.md).
Write \(C_j=f(y^j r)f(y^{j+1}r)\) and
\(\rho=\mathbb E C_0\). The
[joint signed-weight bound](fermat-joint-sparse.md) gives (4)
for \(a=y\), also after any odd change of stride. We have
\(y^4=2^e\) for an odd \(e\), and \(f(2r)=-f(r)\).
Consequently
\[
 C_0 C_1 C_2 C_3=-1,\quad C_{j+4}=C_j,\quad
          (C_0C_1)(y^2r)=-(C_0C_1)(r).
\]
Thus all adjacent pair means vanish. The opposite pair
\(C_0 C_2\) is negated under one step, so its mean vanishes
as well. By shift invariance each individual sign mean is \(\rho\) and
\(\mathbb E C_0C_1C_2=-\rho\). Expanding the three sign
indicators gives the exact probability at
\((s_0,s_1,s_2)\in\{-1,1\}^3\)
\[
             \frac{1+\rho(s_0+s_1+s_2-s_0s_1s_2)}8 .
\]
The coefficient of \(\rho\) is always \(\pm2\).
This proves (2). Also \(C_0C_1\) reads the doubled block.
The translated affine Collatz branch has the same signs here
since a displacement from 1 is multiplied by \(3/4\), and
the extra rotation by an even exponent preserves \(f\).

**OPEN.** An estimate on the single critical phase that forces
a violation of the four-block product is still missing.
The short orbit itself enforces that product exactly.

**FINITE-EXACT.** At \(F_3\) all 32 strides below \(8k\) that
are odd have zero signed sum \(Q\rho\). At \(F_4\), 32
have sum 1408 and 32 have sum \(-1408\). Thus exact balance
at the earlier level is not necessary for a short orbit.

## Finite controls

Run [the checker](../04-computation/experiments/fermat_carry_high_moments.py).

    python3 -B 04-computation/experiments/fermat_carry_high_moments.py
    python3 -OB 04-computation/experiments/fermat_carry_high_moments.py

It compares actual sliding XORs against the endpoint signs and
the full three-bit distribution for every odd stride modulo
\(8k\) on \(F_3,F_4\). It checks the singleton and carry errors
exhaustively on smaller block lengths, and includes a composite
where the four-block law fails.
