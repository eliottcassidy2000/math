# Rank and bias of the four-height test

**PROVED.** At a composite Fermat number with nontrivial long
multiplier, every one of the eight odd four-bit outputs occurs.
Four evaluations are optimal if only earlier output bits guide
the flips. **One local side bit reduces four evaluations to two.**
On an explicit set of \(8k\) marked doubling orbits the quadratic
form has full rank even after fixing all other heights.

Use the [four-height notation and prime case](fermat-27-synthesis.md#the-four-evaluations).
Put \(n\ge3,\ k=2^n,\ P=2^k+1,\ L=(P-1)/(4k),\ y=3^{L/2}\),
\(H=\langle2\rangle\). On the \(2L\) nonzero doubling orbits
\(X\), including nonunits, let
\[
 q(x)=h(yx)+h(x),\quad
 K(h)=\sum_{x\in X}q(x)\big(q(27yx)+q(27y^3x)\big).
\]
All heights satisfy \(h(2x)=h(x)+1\). For probability statements
choose one independent uniform bit per orbit and extend by this
flip. The actual popcount is a single specified height. It need
not behave like a random one.

## Cycle formula

At a prime \(K=1\) identically. At a composite the
[order bound](fermat-carry-moment-ranks.md#1-the-block-recursion-and-the-two-lifts)
gives \(4k\mid\operatorname{ord}_P(3)<L\). In particular \(y\)
has odd order. A flipping height \(h_0\) invariant under \(y\)
exists by summing the translates of any flipping height over
\(\langle y\rangle\). Write \(h=h_0+v\) with \(v\) an arbitrary
bit on each orbit.

Consider one cycle of multiplication by 3 on \(X\), of length
\(m=\alpha b\) with \(\alpha\) a power of two and \(b\) odd.
Set \(g=\gcd(b,L+3)\). The contribution \(Q(v)\) to \(K(h)\)
has polar rank \(\rho\) and normalized Walsh bias \(\beta\)
given by
\[
 \boxed{\rho=m-\alpha-\min(2,\alpha)(g-1),\qquad
 \beta=\mathbb E(-1)^{Q(v)}=2^{-\rho/2}
 \begin{cases}
  1&\alpha>1,\\
  (-1)^{((m/g)^2-1)/8}&\alpha=1.
 \end{cases}}                                                   \tag{1}
\]
The polar form is \(Q(v+w)+Q(v)+Q(w)=v^\top Dw\).
For any linear frequency \(\ell\), the bias after adding
\(\ell^\top v\) is zero off \(\operatorname{im}D\), and is
\((-1)^{Q(w)}\beta\) when \(\ell=Dw\).

**Proof.** With \(Tv_i=v_{i+1}\) on cyclic indices, \(q=(1+T^{L/2})v\).
Moving the first factor to the right of the dot product gives
\[
 Q(v)=v^\top T^3(1+T^{2L})v,\qquad
 D=T^{-3-2L}(1+T^{2L})(1+T^{2L+6}).
\]
The nullity is the degree of the gcd with \(T^m+1\), ignoring
the invertible monomial. Indeed after cancelling that gcd the
kernel consists of multiples of the remaining modulus. The
root 1 contributes \(\alpha\) since \(\alpha<L\). The other
\(g-1\) common roots contribute \(\min(2,\alpha)\) each since
\(2L+6=2(L+3)\) has exactly one factor of 2.

If \(m\) is even both lags are odd, so \(Q\) pairs the even
sites against the odd ones. The cross matrix has rank \(\rho/2\).
Averaging first on one color gives (1), and \(Q\) vanishes on
the radical.

Suppose \(m\) is odd. The radical consists of the \(g\)-periodic
vectors by the formula for \(D\) and the nullity. Choose \(a>0\)
with \(2^a\equiv1\bmod m\). Frobenius gives \(D^{2^a}=D\),
so \(S=D^{2^{a-1}}\) is a symmetric square root with the same
kernel. Its range consists of the vectors of even weight in
each residue class modulo \(g\). Thus
\[
                  Q(v)=\binom{|Sv|}{2}\pmod2 .
\]
Both sides have polar matrix \(D\), since the polar of the
binomial on even vectors is the dot product. Their difference
is a shift-invariant linear form vanishing on the constant one
vector, hence zero as \(m\) is odd. On each block of odd size
\(j=m/g\) the signed sum on even vectors is
\(\operatorname{Re}(1+i)^j=(-1)^{(j^2-1)/8}2^{(j-1)/2}\).
There are \(g\) independent blocks, with \(g\) odd. This gives
(1) and again \(Q\) vanishes on the radical. The frequency
claim follows by translating by \(w\) or by a radical element
on which the frequency is nonzero.

**Global consequence.** Let \(R\) be the sum of the ranks over
all cycles. At a composite the global bias is **positive**,
\(B=2^{-R/2}\). Indeed \(J=1+2^{k/2}\) acts as a fixed-point-free
involution on \(X\), since \(J^2=2^{1+k/2}\) flips the height.
It commutes with tripling and must pair the odd cycles with
others of the same length. This cancels their signs in (1).

## The joint law

Write \(Q,D,\beta\) for one cycle, or for the direct sum and
its global bias. For any list of additive offsets \(w_i\)
and subset \(I\), the joint Walsh moment of \(Q(v+w_i)\) is
\[
 \mathbb E(-1)^{\sum_{i\in I}Q(v+w_i)}
   =(-1)^{\sum_{i<j,\ i,j\in I} w_i^\top D w_j}
   \begin{cases}
     \beta & |I|\text{ odd},\\
     [D\sum_{i\in I}w_i=0]& |I|\text{ even}.
   \end{cases}                                                 \tag{2}
\]
Expand the exponent and use (1) and vanishing on the radical.
This also specifies all distributions on cycles where the
markers collide or the mixed coefficient vanishes.

Take offsets \(0,e,f,e+f\) with \(e=1_H,\ f=1_{27H}\).
At a composite with \(y\ne1\), \(e^\top Df=1\) by the
[two-flip calculation](fermat-27-synthesis.md#composite-case-and-the-two-flips).
Every output has a single exceptional position. It is uniform
among the four positions even conditional on the majority,
by translation by \(e,f\). The probability of **each** word is
\[
    \frac{1+2B}{8}\quad\text{at weight one},\qquad
    \frac{1-2B}{8}\quad\text{at weight three}.
\]
Indeed the expected sign of a uniform position is \(B\).
Both probabilities are positive by the rank bound below.
At \(y=1\) the tuple is always \(0000\), at primes always
\(1111\).

## A fixed set of 8k independent sites

**PROVED.** Assume \(P\) composite and \(y\ne1\). Set \(d=4k\).
The cycle of \(H\) has length \(m=\operatorname{ord}_P(3)=Md\)
since \(\langle3\rangle\cap H=\{1\}\). Put
\(r=2L/d\bmod M\). This residue has odd order greater than one
in the additive group, since it describes \(y^4\) in steps of
\(d\). In particular \(M\ge3\). The following **fixed** exponents
give a nonsingular restriction of \(D\) to \(2d\) orbits \(3^jH\):
\[
 j=6i+d(\phi_i+a)+\delta,\quad
 0\le i<d/2,\quad a=0,1,\quad \delta=0,3,\quad
 (\phi_i)=(0,2,4,2,0,0,\ldots).
\]
Thus even with all other heights fixed arbitrarily, the absolute
bias on these sites is \(2^{-4k}=(P-1)^{-4}\), by completing
the square in a nonsingular quadratic form. In particular
\(R\ge8k\).

**Proof.** The base residues \(6i+\delta\bmod d\) are distinct,
and the two lifts over each are distinct. For \(M=3\),
\(g=\gcd(3,L+3)=1\), and (1) shows that the radical consists
exactly of the \(d\)-periodic vectors. The selected sites omit
one lift of each residue, giving a complement to this radical.

For \(M>3\) edges in the polar matrix have differences
\(\pm3,\pm(3+dr)\bmod m\). Modulo \(d\) these run along the
cycle of step three. Between \(\delta=0\) and 3 within a pair
of base residues the block in lift indices \(a,b=0,1\) is
\[
                 C_{ab}=[b-a\in\{0,r\}\bmod M].
\]
This matrix is unit triangular. From \(\delta=3\) to the next
\(\delta=0\) the block \(E_i\) uses the same test with
\(\phi_{i+1}-\phi_i+b-a\), taking \(\phi_{d/2}=-3\) at the
seam. A kernel vector of the square cross matrix must satisfy
\(Cx_{i+1}=E_i^\top x_i\) cyclically. For \(M\ge6\) one of
the first shifts \(+2,-2\) gives a zero block, since \(r\)
cannot lie in both \(\{1,2,3\}\) and \(\{-1,-2,-3\}\)
modulo \(M\). The possible overlap at \(M=6\) has order two.
The same argument works for \(M=5,\ r=\pm1\).
For \(M=5,\ r=\pm2\), \(C=I\) and the two successive shifts
of sign opposite to \(r\) give the same strictly triangular
block twice. Its square vanishes. These cases exhaust the
possibilities and force every \(x_i=0\), proving the claim.

## Sharp cost of forcing a zero

Count queries to \(K\) on translates of an arbitrary starting
height. The target is to **obtain** a zero for every starting
height at a composite with \(y\ne1\). This is a query statement,
not an arithmetic complexity bound.

* With no information on the height except previous \(K\) bits,
  four queries suffice and are necessary, even with arbitrary
  offsets. On the all-ones branch of a strategy making at most
  three queries, absorb the first offset into \(v\). To give
  equal answers at \(v,v+a,v+b\) requires two linear equations
  \(v^\top Da=Q(a),\ v^\top Db=Q(b)\). They are consistent,
  since \(Q\) vanishes on the radical and is constant on its
  cosets. The solution space has codimension at most two. It
  cannot lie in \(Q=0\), since the direction of a constant
  affine subspace is totally isotropic and hence has codimension
  at least \(R/2\).
* With **one affine side bit**, two queries suffice. Set
  \(A=27,\ C=27y^4\) and
  \[
         \gamma=1+h(A)+h(A^{-1})+h(C)+h(C^{-1}).
  \]
  Use \(K(h+\gamma f)\) and \(K(h+\gamma f+e)\).
  In fact \(\gamma=1+K(h)+K(h+e)\). To see this expand
  the change of the two factors. The terms linear in \(q\)
  telescope to \(h(A)+h(C)\) and \(h(A^{-1})+h(C^{-1})\).
  The self term \([A\in H]+[C\in H]\) is zero since neither
  power of 3 has even exponent and the period modulo \(H\)
  is even. The new pair therefore differs at every composite
  with \(y\ne1\), since flipping \(f\) changes this derivative
  by one. Its two orders are equiprobable for uniform heights,
  by flipping \(e\). The pair is \(00\) at \(y=1\) and \(11\)
  at primes.
* A **single** translated query needs at least \(R/2\) affine
  side bits, since each advice fiber must translate into \(Q=0\).
  Exactly this many suffice in the abstract model. On each even
  cycle leave one color free and restrict the other to the kernel
  of its cross pairing. On paired odd cycles require equality
  modulo the radical after identifying the cycles by \(J\).
  This gives a zero subspace of codimension \(R/2\). Its coset
  coordinates relative to \(h_0\) give the required affine bits.
  This last construction uses cycle data.

For the actual popcount the side bit simplifies to
\[
              \gamma=[n\equiv2\bmod3]+h(C)+h(C^{-1}).
\]
Indeed \(h(27)=1\). Write \(27x=1+jP\) for the positive
inverse \(x\) and \(1\le j<27\). Then
\(x-1=\lfloor j2^k/27\rfloor\). The binary expansion of \(j/27\)
has an 18-digit repeating block of weight nine since
\(2^9\equiv-1\bmod27\). Thus \(k\bmod36\) determines the
parity, including \(j=-P^{-1}\bmod27\). For \(n\bmod6=0,\ldots,5\)
the residues of \(k\) are \(28,20,4,8,16,32\) respectively,
giving \(h(x)=0,0,1,0,0,1\).

## Finite controls

**FINITE-EXACT.** At \(F_5\) the cycle decomposition gives

| Additive order | Tripling length in \(X\) | Cycles | Rank per cycle |
|---:|---:|---:|---:|
| 641 | 10 | 1 | 0 |
| 6700417 | 17449 | 6 | 17448 |
| 4294967297 | 11167360 | 6 | 11167224 |

The full rank is **67,108,032**, nullity **832**, bias
\(2^{-33,554,016}\). The actual height gives
[1000](fermat-27-synthesis.md#the-actual-unmodified-word).
Here \(\gamma=0\), so the reduced pair is \(10\).

The [checker](../04-computation/experiments/fermat_flip_rank.py)
computes this decomposition, checks the side bit and direct
product differences at \(F_3,\ldots,F_{10}\), and enumerates
every height on 72 model cycles of lengths 1 through 18 for
\(L=32,64,128,256\), including all 16 moments in (2) for the
two markers. It tests the fixed restriction for \(d=32,64,128\),
\(3\le M\le31\) and all nonzero \(r\bmod M\) of odd additive
order, totaling 930 cases.

    python3 -B 04-computation/experiments/fermat_flip_rank.py

**OPEN.** No rank lower bound here rules out the prime branch.
Even the fixed set of \(8k\) sites has been proved nonsingular
only after assuming a composite and \(y\ne1\).

<details>
<summary>Exact output and SHA-256 checksums</summary>

```text
72 model cycles, all 16 joint moments
full rank marker controls 930
F5 additive order, cycle size, count, rank, sign 641 10 1 0 1
F5 additive order, cycle size, count, rank, sign 6700417 17449 6 17448 1
F5 additive order, cycle size, count, rank, sign 4294967297 11167360 6 11167224 1
F5 total rank and nullity 67108032 832
inverse-27 side bits F3..F10 11001111

f39d5522b5149b901f0689c6a6aee13e6ac127c0d2ceed46f17b9994c7df55f7 fermat_flip_rank.py
d1d1131a95ece32cb5abf07e11838335210a2199e0681a842ffc376b4b4db7f3 stdout
```

</details>
