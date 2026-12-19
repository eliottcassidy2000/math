# Pascal moments, orbit charges and a smaller Fermat rank test

**PROVED.** Let
\[
 n\ge3,\quad k=2^n,\quad P=2^k+1,\quad D=k-n-1,\quad N=2^D,\quad
 H=\langle2\rangle,\quad i=2^{k/2},\quad B=1+i\pmod P.
\]
Take **any** nonzero residue \(r\), even a nonunit, and use positive
representatives in all digit functions. Write \(p(r)\) for the parity
of the minimum signed binary weight of \(r\bmod P\), and put
\[
 \phi(r)=\operatorname{popcount}(r-1)\bmod2,\qquad
 \psi(r)=\phi(r)+\phi(Br)\in\mathbb F_2.
\]
For each \(h\ge0,\ d=2^h\) define two binary sequences
\[
 A_h(j)=\phi(3^{dj}r)+\phi(3^{d(j+1)}r),\qquad
 C_h(j)=\psi(3^{dj}r)+\psi(3^{d(j+1)}r).
\]
These are computed recursively by XORing consecutive disjoint pairs.
The starting rows are \(A_0(j)=p(3^j r)\) and
\(C_0(j)=p(3^j r)+p(3^j Br)\) by the
[weight formula](fermat-rule90-tripling.md#1-a-weight-formula-for-every-nonzero-residue).
Thus \(A_h\) requires only the actual tripling orbit for \(r=1\).
The extra input for \(C_h\) is a specified function of the same
residue, obtained by adding its rotation by half a block.

For \(0\le h\le\min(n+2,D-1)\) the infinite Hankel ranks obey

| | \(A_h\) | \(C_h\) |
|---|---:|---:|
| \(P\) prime | \(N/d\) | \(N/(2d)\) |
| \(P\) composite | \(\le R/d-1\) | \(\le R/d-1\) |

Here \(R=\operatorname{ord}_P(3)<N/2\) in the composite case.
In each prime case every consecutive square Hankel block of the
indicated size is invertible. In particular for \(n\ge4\), taking
\(h=n+2\) gives a **single-bit observation** with the smaller
test
\[
 \boxed{\quad P\text{ prime}\iff
    \det_{\mathbb F_2}(C_{n+2}(a+s+t))_{0\le s,t<N/(8k)}=1
 \quad}
\]
for every starting time \(a\ge0\). The matrix side drops by a factor
\(8k\) from the [original parity criterion](fermat-rule90-tripling.md).
The block spacing increases. This does not give a faster primality
test than repeated modular squaring.

**OPEN.** At \(n=33\) the new side is \(2^{8\,589\,934\,522}\).
A dependence at this or any other allowed scale for every \(n\ge33\)
would suffice. The reductions below show exactly why an orbit
charge found somewhere in the state space is insufficient.

## 1. The block recursion and the two lifts

Since \(2^k=-1\bmod P\), the order of 2 is \(2k\) and
\(B^2=2^{1+k/2}\) generates \(H\). Hence \(B\) generates
a group of order \(4k\). These facts persist modulo **every**
nontrivial divisor of \(P\). The \(k\)-bit word for \(r-1\)
under doubling shifts with the dropped bit complemented on
reinsertion. This gives
\[
  \phi(2r)=1+\phi(r),\quad
  \psi(2r)=\psi(r),\quad
  \psi(Br)=1+\psi(r).
\]
In particular \(B\) and \(\psi\) encode the second stage of the
[weight-two to weight-one branch](fermat-spine-twins.md#exactly-which-two-terms-square-to-one).
For \(F=A,C\) the recursion is
\[
     F_{h+1}(j)=F_h(2j)+F_h(2j+1).
\]
Each stage is one Rule 90 update on the staggered lattice followed
by reading alternate positions. Replacing each factor 3 by \(3/4\)
leaves the sequences unchanged because both colors are invariant
under multiplication by 4. Translation by 1 turns this into the
affine Collatz branch \(x\mapsto(3x+1)/4\) modulo \(P\).

If \(P\) is prime then 3 has order \(2^k\) since it has Jacobi
sign \(-1\). Thus \(3^N\) is an odd power of 2 and \(3^{N/2}\)
belongs to \(BH\). The color in \(A_h\) flips after \(N/d\)
steps, the one in \(C_h\) after \(N/(2d)\). Taking the first
difference gives a period of the respective length and an odd
XOR across it. A binary period of length \(2^b\) with odd XOR
has independent translates since its polynomial is a unit
modulo \(X^{2^b}-1=(1+X)^{2^b}\). This also proves the consecutive
Hankel assertion.

If \(P\) is composite, the [Jacobi argument](fermat-early-pepin.md#5-all-orbit-intersections-including-the-collatz-branch)
gives \(-1\notin\langle3\rangle\). The intersection of
\(\langle3\rangle\) and \(\langle B\rangle\) is trivial since
every nontrivial subgroup of the latter contains \(-1\).
Thus \(4kR\le\varphi(P)<P-1\). Also \(4k\mid R\).
Indeed some prime \(\ell\mid P\) has \((3/\ell)=-1\), so
the 2-part of the order of 3 there is the full 2-part of
\(\ell-1\). The order of 2 is \(2k\), hence \(\ell\equiv1\bmod8\).
Therefore 2 is a square and \(4k\mid\ell-1\).
For either color its time samples now have period \(R/d\),
so the XOR of the \(R/d\) translates of their first difference
vanishes. This proof works for every \(r\). The same relation
even works simultaneously for all spatial rotations and all
starting residues. It uses compositeness in deriving the period
bound.

For \(h=D-1\) the two-color read at \(j=0\) compares \(r\)
and \(x_{D-1}r\) with \(x_t=3^{2^t}\). At a prime it is 1 for
every \(r\). At a composite and \(n\ge4\), multiplication by
\(x_{D-1}\) has odd order by the
[quarter-depth bound](heraclitus_fermat_deep_2adic_factors_classical_cutoff_20261215.md)
and CRT, since \(v_2(R)<k/4\le D-1\). Thus **each** orbit
of this last permutation has at least one zero comparison.
The comparison at \(r=1\) alone need not witness this.
The [Pythagorean tree map](fermat-spine-twins.md#the-tree-isomorphism-and-the-squaring-operation)
realizes \(x_t\) as the odd leg after \(t\) squarings of the
root triple. For general seed \(r\) the positive leg can be
chosen in its residue class on the consecutive-parameter spine.

## 2. Which spatial channels require rank?

Let \(b_l(r)=\lfloor2\{2^l r/P\}\rfloor\),
\(q_l(r)=[1/3<\{2^l r/P\}<2/3]\) and \(S\) advance \(l\).
The binary word \(b\) has complementary halves of length \(k\).
The \(q\) word is \(k\)-periodic. We use the
[carry identity](fermat-rule90-tripling.md#2-the-exact-update-with-carries)
\[
 b(3r)+b(r)=S q(r),\qquad E(r)=(1+S)b(r).
\]
In particular \(E\) is \(k\)-periodic with odd sum.
For \(0\le s<k\) take the spatial Pascal moments
\[
 M_s(j)=\bigoplus_{l=0}^{k-1}\binom ls q_l(3^j r).
\]
The zeroth moment \(M_0\) here is \(A_0\), and \(M_{k-1}\)
is one ternary digit parity channel. Let \(\mu_s\) be the
multiplicity of the factor \(X+1\) in the minimal shift
annihilator of \(M_s\) over \(\mathbb F_2\), with multiplicity
zero for the zero sequence.

Let \(c>0\) be the first return to a rotation, and choose the
unique \(0\le e<2k\) with
\[
                    3^c r=2^e r\bmod P.
\]
Existence follows from finiteness, and uniqueness from the order
of 2 modulo \(P/\gcd(P,r)\). Set \(a=2^{v_2(c)}\).
If \(e=0\) then \(\mu_s<a\) for every \(s\).
Otherwise put \(z=2^{v_2(e)}\), so \(z\mid k\). The full pattern is
\[
 \boxed{
 \begin{aligned}
 \mu_s &\le a(1+\lfloor s/z\rfloor),\\
 \text{equality} &\iff z\mid(s+1).
 \end{aligned}}                                                \tag{1}
\]
In particular, at a prime \(c=N,\ e\) odd and every channel
has **full rank** \((s+1)N\), as the periods are powers of two.
In the composite case at any unit \(r\), \(c=R,\ e=0\).
Every channel simultaneously falls below \(2^{v_2(R)}\) in
multiplicity, and no full temporal rank exceeds \(R-1\).

**Proof.** On the space of \(k\)-periodic words set
\(y=1+S\). Identify a word \(v\) with
\[
     V(t)=\sum_{l=0}^{k-1} v_l(1+t)^l \ \bmod t^k.
\]
The coefficients are the moments. The shift \(S\) multiplies
by \((1+t)^{-1}\) since \((1+t)^k=1\bmod t^k\).
Thus \(y\) raises the initial vanishing order by one, and odd
words have initial order zero.

Telescoping over \(c\) times gives
\[
                   S\sum_{j<c}q(3^jr)=(1+S^e)b(r).
\]
If \(e=0\) the right side vanishes. Otherwise it equals
\(y^{z-1}V_0(y)E(r)\) with \(V_0(0)=1\), since
\(1+S^e=y^z V_0(y)\). This factorization is first made on
the length-\(2k\) word \(b\), so it also holds at \(e=k\),
where the right side is the all-ones word. Consequently
the first nonzero moment of the sum is at index \(z-1\).

Let \(U\) advance time and \(L=1+U^c\). Since \(U^c q=S^e q\),
\(L^j M_s\) is \(M_{s-jz}\) plus lower moments if \(s\ge jz\),
and zero otherwise, for \(e\ne0\). Put \(j=\lfloor s/z\rfloor\).
Then \(L^j M_s\) has period \(c\), and its sum over that period
is 1 exactly at \(s-jz=z-1\). For any sequence of period \(c\)
its multiplicity at \(X+1\) is at most \(a\), attaining \(a\)
exactly when that sum is 1. Indeed the sum uses the operator
\((1+U^c)/(1+U)\), which removes every other factor and all
but the last copy of \(X+1\). Applying \(L^j\) subtracts
\(ja\) from the original multiplicity, down to a minimum of zero.
This proves (1). For \(e=0\) each channel already has period
\(c\) with zero sum, giving the strict bound.

## 3. The spatial charge is compulsory even at composites

On the \(N\) classes of nonzero residues modulo multiplication by
\(H\), let \(T\) be multiplication by 3. Each cycle has a well-defined
charge
\[
          \chi=\sum_{j<c}p(3^j r)=e\bmod2,
\]
by telescoping with \(\phi\). This calculation is independent of
the starting class on the cycle and of its representative. The
XOR of **all** charges is always 1. Indeed
\[
 \sum_{r=1}^{P-1}w(r)=k\,\#\{1\le r<P:P/3<r<2P/3\}
                     = k(P+1)/3
\]
by the spatial formula and \(P\equiv2\bmod3\). Each class has
\(2k\) representatives of equal weight. After division the sum
is \((P+1)/6\), odd since \(P\equiv5\bmod12\).

There is a precise location for this obligatory charge. For
\(d\mid P,\ d>1\) consider just the classes with
\(P/\gcd(P,r)=d\). The charge sum on this part is
\[
 \boxed{\quad 1\quad\text{exactly if}\quad d=\ell^j
      \text{ for a prime }\ell\text{ with }(3/\ell)=-1.\quad}     \tag{2}
\]
Otherwise it is zero. The statement concerns the sum, so a zero
may include pairs of charged cycles.

In fact the part in question identifies with
\((\mathbb Z/d\mathbb Z)^\times/\langle2\rangle\) by dividing
the representatives by \(P/d\). There are
\(\varphi(d)/(2kc)\) cycles, all with the same \(e\). If \(d\)
has two or more distinct prime factors, then
\[
 v_2(c)\le\max_{\ell\mid d}v_2(\ell-1),\qquad
 v_2(\varphi(d))=\sum_{\ell\mid d}v_2(\ell-1)
\]
over prime factors \(\ell\). Each summand is at least \(n+2\).
Hence the number of cycles is even. For \(d=\ell^j\), the
multiplicative group is cyclic, and the number of cycles is the
index of \(\langle2,3\rangle\). This index is odd precisely when
3 is a nonsquare, since 2 is a square and the kernel of reduction
to \(\ell\) has odd order. In that case 3 generates the whole
2-primary part in the sense that its cyclic group contains this
part. Its first power in \(H\) generates \(H\), giving odd
\(e\). This proves (2).

Consequently at every composite \(P\) **each charged cycle
consists entirely of nonunits**. The converse need not hold.
There is still at least one charged cycle. A proof that sought
to erase the charge on all odd \(E\) words, or to construct a
binary potential changing by \(p(r)\) under \(T\) on the whole
rotation quotient, would therefore fail for every \(n\).
On the actual unit component the required potential exists exactly
in the composite case. An even sum around its cycle is necessary
and sufficient by assigning the potential from any initial value.
This is a localization requirement on a proposed rank proof.

## 4. Recursive agreement of local orientations

The moment profile also records why an uncharged class can have
some maximal-rank channels. Work on a part indexed by \(d\) in §3.
For every prime power \(v=\ell^j\) exactly dividing \(d\), write
\(\operatorname{ord}_v(3)=2^{h_v}m_v\) with \(m_v\) odd.
The exponent \(e\) is nonzero exactly if all the \(h_v\)
coincide at a positive value \(h\). Indeed the first condition
is equivalent to \(-1\in\langle3\rangle\bmod d\).
A common power giving \(-1\) must have 2-adic valuation \(h_v-1\)
at every component. Conversely use the exponent \(2^{h-1}m\)
with \(m=\operatorname{lcm}_v m_v\).

In this case set \(u=n+1\) and \(j_0=\min(h,u)\).
There is a unique odd label \(\beta_v\bmod 2^{j_0}\) for each
component specified by
\[
               3^{2^{h-j_0}m}=2^{2^{u-j_0}\beta_v}\pmod v .
\]
Indeed both sides generate the unique subgroup of order
\(2^{j_0}\) for suitable odd labels, by cyclicity.
Starting with the common first low bit 1, extend the low-bit
label one bit at a time while all components agree.
Let \(b\) be the final number of common bits. Then
\[
               c=2^{h-b}m,\qquad z=2^{u-b}.                    \tag{3}
\]
To prove this, an element of order \(2^j\) of \(\langle3\rangle\)
is in \(H\) if and only if \(j\le j_0\) and the labels agree
modulo \(2^j\), by raising the displayed powers to \(2^{j_0-j}\)
then an odd power. Thus the intersection has order \(2^b\),
which gives (3). In particular \(\mu_{k-1}=2^{h-1}\) by (1),
whereas \(\mu_0\) reaches its upper bound exactly when
\(b=u\). This separates the local half-turn agreement from
agreement in every orientation bit.

Neither the charge sum nor its recursive refinement supplies a
proper divisor at an unknown index. The needed uniform step is
to force the charge off the actual orbit, or equivalently obtain
a rank defect using the arithmetic of that orbit without already
assuming compositeness.

## 5. Exact controls

**FINITE-EXACT.** Run
`python3 -B 04-computation/experiments/fermat_carry_moment_ranks.py`.
The script checks every spatial moment on the following orbits
starting at \(r=P/d\). It folds the full period by its 2-part
before computing the multiplicity, which preserves the residue
of the period polynomial modulo \((1+X)^{2^{v_2(\mathrm{period})}}\).
For \(F_3\) it also computes each rank by binary row reduction.

| \(n\) | \(d\) | \(c\) | \(e\) | \(\mu_0\) | \(\mu_{k-1}\) |
|---:|---:|---:|---:|---:|---:|
| 3 | 257 | 16 | 11 | 16 | 128 |
| 4 | 65537 | 2048 | 19 | 2048 | 32768 |
| 5 | 641 | 10 | 15 | 2 | 64 |
| 5 | 6700417 | 17449 | 46 | 0 | 16 |
| 5 | 4294967297 | 11167360 | 0 | 124 | 123 |
| 6 | 274177 | 153 | 4 | 0 | 16 |

For \(F_5\) the unique cycle on denominator 641 carries the
global odd charge. The actual unit cycle has a large but deficient
multiplicity \(124<128\). At the last squaring comparison
\(C_{D-1}\), the unit orbit starts \(1,1,0\), so the first
comparison alone gives the prime value even here.

The checker also compares the two Collatz and tripling reads on
complete blocks for \(F_3,F_4\) at each allowed scale and for
\(F_5\) at \(h=7\). It checks (2) and (3) by order and minimal
return tests on these denominators and the six pair products from
the divisors \(114689,26017793,63766529,190274191361\) of
\(F_{12}\). Four pairs fail at the half-turn. For the other two,
the first and last divisors agree for one low bit, and the middle
pair for two low bits. No large-index conclusion follows from
these controls.
