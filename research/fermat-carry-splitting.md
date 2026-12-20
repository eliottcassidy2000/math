# Two Collatz projections of the one-round kernel

**PROVED.** Put \(k=2^n,\ n\ge3,\ q=2^k,\ P=q+1\). Work on
\(\mathbb Z/P\) over \(\mathbb F_2\). Write \(W=1_{\ne0}\), \(\delta=\delta_0\),
\(H=\langle2\rangle\), and use the
[one-round Nim row](fermat-first-round-rank.md)
\(a=1_{U^2\cup3U^2}\), with \(U\) the unit group. A star means cyclic
additive convolution. The matrix in question is \(A=(a(i+j))\).
Reversing the output gives convolution by \(a\) since \(a\) is even.

There are **two explicit null vectors** \(D_1,D_2\). Their definitions
use neither prime factors nor an orbit return time. Both vanish at a
prime. At a composite, each has an **odd** number of doubling orbits
in its support, each has spatial Boolean degree **exactly \(k-2\)**,
and their translates give disjoint summands spanning the even-weight
part of the kernel. In particular the two are independent of one
another and of the constant vector. The following parity test uses
just one of them, and even the same two missing bits at every width.

## The two vectors and one coefficient

Set \(h(0)=0,\ h(x)=\operatorname{popcount}(x-1)\bmod2\) on positive
representatives \(1\le x<P\). For \(s=1,2\) put
\[
 G_s(x)=h(3x/2^s)+h(x),\qquad D_s=(\delta+a)*G_s.
\]
These are the displacement multipliers of the
[two affine Collatz branches](fermat-collatz-centers.md), centered at
\(-1,+1\) respectively. They compare the same displacement in two
coordinate systems. There is no assumption on the itinerary of any
positive integer. By the [signed-weight identity](fermat-rule90-tripling.md#1-a-weight-formula-for-every-nonzero-residue)
and \(h(2x)=h(x)+W(x)\), \(G_2\) is parity of the minimum signed
binary weight and \(G_1=W+G_2\).

For a doubling-invariant word \(f\) vanishing at zero let
\(\pi(f)=|\operatorname{supp}f|/(2k)\bmod2\).
Every nonzero orbit has \(2k\) elements, including on nonunits, since
\(2^k=-1\) modulo every nontrivial divisor of \(P\).
With \(x-1\) as the \(k\) input bits, the
[signed rotation count](fermat-carry-fourier-degree.md#exact-degree-of-the-mark-itself)
says that \(\pi(f)\) is the coefficient of the monomial missing bits
zero and one. Higher coefficients vanish. In particular
\[
 \boxed{
 \bigoplus_{\substack{1\le x<P\\x\equiv1\bmod4}}D_s(x)
   =\pi(D_s)=1+\pi(aG_s)=[P\text{ composite}], \qquad s=1,2 .
 }                                                        \tag{1}
\]
Inside \(\pi(aG_s)\) the multiplication is **pointwise**. The parity
read therefore needs just the occupied starts of the specified weight
parity, one representative per doubling orbit. No convolution has to
be computed for (1).

**Kernel proof.** Every such \(f\) is an idempotent for convolution
since squaring doubles the indices. It has even weight, so \(W*f=f\).
Consequently \(a*D_s=0,\ G_1*G_2=0,\ D_1*D_2=0\) and
\[
                     D_1+D_2=W+a.
\]
On even words killed by \(a\), convolution by \(W+a\) acts as the
identity. This proves the direct sum assertion by applying each
idempotent. The all-ones vector has odd weight and belongs to the
kernel. At a prime \(a=W\), so \(D_s=0\).

**Why the parity is exact.** For any two such words,
\[
                \pi(f*g)=\pi(fg).
\]
For single orbits \(X,Y\) count ordered pairs with nonzero sum, modulo
simultaneous doubling. There are \(2k-[X=Y]\) classes, since
\(-1\in H\). The coefficient at zero vanishes by even orbit size.
Linearity proves the identity. In particular the parity in the product
is an intersection test, even if the convolution itself is dense.

Here is a useful sign calculation. On any union \(B\) of nonzero
doubling orbits stable under tripling, multiplication by \(3/2^s\)
permutes the blocks and rotates each block. Interchanging two blocks
has even sign. Relative to chosen representatives the parity of each
rotation is \(G_s\) at the source, plus the two representative
\(h\)-bits. The latter cancel over the permutation. Hence
\[
       (-1)^{\pi(1_B G_s)}
          =\operatorname{sgn}(x\mapsto3x/2^s\text{ on }B).
                                                               \tag{2}
\]
On all nonzero residues the sign is negative. For tripling, list
the residues \(0,\ldots,P-1\) in their natural order. The three
increasing runs in the image contain numbers congruent to \(0,1,2\)
modulo three, respectively, as \(P=3m+2\). The run sizes are
\(m+1,m+1,m\). Each of the three pairs of runs contributes
\(m(m+1)/2\) inversions. Since \(m\equiv1\bmod4\), this is odd.
Zero stays fixed. Doubling contributes even sign, one rotation on
each of the even number \(q/(2k)\) of blocks. Thus \(\pi(G_s)=1\).

On the occupied subgroup of units at a composite the sign is positive.
Write \(r=\omega(P)\) and \(h_p=v_2(p-1)\) for \(p\mid P\). By the
[first-round calculation](fermat-nim-counter.md#one-round-already-detects-something-weaker-than-an-odd-marked-cycle),
\(r\ge2,\ h_p\ge n+2\), and the subgroup has size
\(\varphi(P)/2^{r-1}\). The 2-adic valuation of the order of any unit
is at most \(\max h_p\), by projection to prime powers. Therefore the
number of equal-length cycles in this subgroup has 2-adic valuation at least
\[
             \sum_{p\mid P}h_p-(r-1)-\max h_p\ \ge (r-1)(n+1).
\]
Here \(3/2^s\) belongs to the subgroup. This proves the sign, hence (1).
The argument works on every coset separately. At a composite **every
unit coset contributes even parity**, and the odd parity comes entirely
from proper nonunits. This last observation also identifies why looking
only for a different unit sign can miss the parity mechanism.

The sign argument is independent of the choice of \(h\) among all
functions with the same doubling rule and value zero at zero.
Adding a doubling-invariant function to \(h\) changes the readings by
a difference along the tripling permutation. This freedom can move
the individual hits. It cannot change (1).

## Both the support size and the rank have the same low bit

For an invariant word as above, the dimension of its additive shift
span divided by \(2k\) has parity \(\pi(f)\). Indeed the Fourier
transform is binary by Frobenius, constant on doubling orbits and zero
at zero. Summing its values over one frequency per nonzero orbit
counts each input orbit in the support once, since for \(x\ne0\)
\(\sum_{t\ne0}\zeta^{tx}=1\) in characteristic two. Fourier support
size is the cyclic rank. Thus both nonzero summands in (1) have
dimension **exactly divisible by \(2k\)**, meaning odd after division.

For the two unprojected words one can compute **both counts exactly**
without a factorization. Let \(M_1=1\), \(M_{2j}=M_j^2-2^{j+1}\) for
dyadic \(j\). Then
\[
   \boxed{\
   \operatorname{rank}G_2=|\operatorname{supp}G_2|
      =\frac{q+1-M_k}{2},\qquad
   \operatorname{rank}G_1=|\operatorname{supp}G_1|
      =\frac{q-1+M_k}{2}. }                                   \tag{3}
\]
Ranks in this display refer to all additive translates.

For the physical count, the [exact carry rule](fermat-rule90-tripling.md#2-the-exact-update-with-carries)
gives \(2^w\) lifts of every nonempty cyclically nonadjacent support of
size \(w\), counting both signs. Include the origin as the empty
support. The signed count with weight \((-1)^w\) is the trace of
\(\left(\begin{smallmatrix}1&-2\\1&0\end{smallmatrix}\right)^k\)
by the two possible previous states. This is \(M_k\) by the determinant
and the trace-of-square identity.

On the Fourier side the [trace-pair identity (2)](fermat-trace-pair.md)
gives two copies of each \(x\in\mathbb F_q\) of absolute trace one,
with reading \(\operatorname{Tr}(1/(1+x))\) after reindexing by
tripling. As \(k\) is even, \(v=1+x\) has trace one too.
The number of hits is twice the number with
\(\operatorname{Tr}v=\operatorname{Tr}(1/v)=1\), hence
\((q+1+K_k)/2\) by expanding the two indicators, where
\(K_j=\sum_{v\in\mathbb F_{2^j}^\times}(-1)^{\operatorname{Tr}(v+1/v)}\).

For completeness \(K_{2j}=2^{j+1}-K_j^2\). Put \(b=2^j\). In the
square \(K_j^2\) group ordered nonzero pairs by sum \(t\) and product
\(d\). In the quadratic extension group elements by relative trace
\(t\) and norm \(d\). The sign in both cases is
\((-1)^{\operatorname{Tr}_j(t+t/d)}\). For each \(t,d\ne0\) the
multiplicities add to two, by the split and irreducible cases of
\(X^2+tX+d\). At \(t=0,\ d\ne0\) each multiplicity is one.
Summing first over \(t\) leaves only \(d=1\), proving the recursion.
Since \(K_1=1,\ K_2=3=-M_2\), this proves (3) for the stated widths.

This is an exact limitation on a possible proof. Equality of the raw
support sizes with their ranks, and even the odd quotients by \(2k\),
persist on **both** sides of the prime/composite split.
The decisive subtraction is how much of each survives multiplication
by the first-round projection.

## Projecting the two-orbit edge

**PROVED.** For \(n\ge4\) take the incoming
[two-orbit comparison](fermat-two-orbit-carries.md)
\[
 L=q/(4k),\qquad z=3^L,\quad J=1+2^{k/2},\qquad
 E(x)=G_2(zx)+G_2(Jx).
\]
The additional null word \(D_E=(\delta+a)*E\) vanishes at a prime
and is **nonzero at every composite**. Its orbit parity is always
zero, so the degree-\((k-2)\) read in (1) misses this word.
Indeed \(\pi(E)=0\). At a composite \(aE\) sums the \(G_2\)
readings on two unit cosets, both even by (2). At a prime \(E=0\)
by the two-orbit comparison. We claim a sharper local result.

At a composite choose any \(p\mid P\) with 3 a nonsquare, available
by the negative Jacobi sign. Fold a word \(f\) to \(f_p(y)\) by
XOR over all \(x\equiv y\bmod p\). This commutes with convolution
and with multiplication of inputs by units. The fold \(a_p\) is
zero, since after fixing one component there is at least one other
prime component with an even number of choices in each allowed
square class. Thus \((D_E)_p=E_p\) and \((D_s)_p=(G_s)_p\).
In particular there is no assumption that \(a\) is \(J\)-invariant.

Put \(c=\operatorname{ord}_p(3)/(2k)\) and \(m=2^{v_2(c)}\).
For any \(y\ne0\bmod p\) write
\[
     B(X)=\sum_{j=0}^{c-1}(D_E)_p(3^j y)X^j .
\]
Then
\[
            \boxed{\operatorname{ord}_{X=1}B=m/2.}             \tag{4}
\]
Indeed the 2-part of the order of 3 is that of \(p-1\) because
3 is a nonsquare, so \(c\) is even. The local group is cyclic.
The subgroup generated by \(3^c\) is the entire doubling group
modulo \(p\), with \(3^c\) an odd power of 2. Also \(J\) has
order \(4k\) there and agrees with \(3^{c/2}\) up to doubling.
The folded \(h_p\) still flips under doubling on nonzero inputs
because the fiber has odd size. Thus the word
\((G_2)_p(3^j y)\) has odd XOR through one period \(c\) by telescoping.
Its polynomial is a unit at \(X=1\).

The two shifts forming the edge multiply that polynomial by
\(X^{-L}+X^{-c/2}\) modulo \(X^c-1\). Here \(m\mid L\), since
\(c\le(p-1)/(2k)<L\) and \(L\) is dyadic. Hence the multiplier
has order \(m/2\) at one, strictly less than the order \(m\)
of the modulus. This proves (4), even when \(c\) has an odd factor.
Equivalently all the XORs of coefficients on indices containing
a given binary submask \(s<m/2\) vanish, and the one at \(s=m/2\)
is one, by expanding at \(X=1\). This is a temporal Pascal mask
on the folded edge. It detects the loss that the spatial two-bit
coefficient cannot see.

For computation, \(h_p(y)=\operatorname{popcount}((P/p)y-1)\bmod2\)
on \(1\le y<p\). In fact \(h(x)\) sums the first \(k\) binary
digits of \(x/P\). At each doubling, the upper half contains
\((P/p-1)/2+[2y>p]\) points of the fiber over the current local
residue \(y\). The first term is even. The resulting digits are
those of \(y/p\), and \(\lfloor qy/p\rfloor=(P/p)y-1\).


## One spatial carry update generates the entire even kernel

**PROVED.** Use the [short-window observation](fermat-carry-short-windows.md)
\(q_i(x)=[1/3<\{2^i x/P\}<2/3]\) and
\(C(x)=q_0(x)+q_1(x)=[|x|_P>P/6]\), where \(|x|_P\) is distance
to zero. Write
\[
       T=(\delta+a)*C,\quad \nu=W+a,\qquad m=\lfloor P/6\rfloor .
\]
The translates of **this one word \(T\)** generate the entire even-weight
kernel of \(A\). There is also an exact boundary identity
\[
        \boxed{T(m+j)+T(m+j+1)=\nu(j)+\nu(3j-2).}              \tag{5}
\]
In particular the right side of (5) is not a sum over a window.
Both neighboring center reads reduce to single inputs of the Nim row.

Indeed the first difference of \(C\) is supported at \(m,-m-1\).
The first difference of \(T\) is therefore the sum of \(\delta+a\)
at \(j,j+2m+1\). Adding the constant one to both gives the same
sum using \(\nu\), and tripling the second argument gives (5)
because \(3(2m+1)=P-2\). This separation is a unit. Taking translates
of the first difference therefore supplies all even combinations of
translates of \(\delta+a\), since the edges of a cycle through all
vertices span the even words. On the kernel \(\delta+a\) acts as
identity. Conversely \(T\) has even weight and is killed by \(a\).
This proves the generation statement.

At a composite let \(\ell\) be the least positive input missed by
the Nim row. Then
\[
          \ell=\min\{|3j-2|:j\in\mathbb Z,\ T(m+j)\ne T(m+j+1)\}.
                                                               \tag{6}
\]
For \(|3j-2|<\ell\) we also have \(|j|<\ell\), so both terms vanish.
Since \(\ell\ge5\) is prime, one of \(\ell,-\ell\) is \(1\bmod3\).
Take this as \(3j-2\), again with \(|j|<\ell\), giving a turn.
By the [explicit character estimate](fermat-first-round-turns.md),
at every composite \(n\ge33\) the projected word must turn within
\((P^{0.1317}+2)/3\) of the boundary \(m\), measuring the first
index of the edge. These are spatial translates. The result does
not place the turn at a specified tripling time.

Two further consequences relate the spatial window to the time tests.

* Replace \(C\) by the logical OR of the first \(b\) updates along
  tripling, \(1\le b\le b_0\), where \(b_0\) is least with
  \(2\cdot3^{b_0}\ge k+1\). The quiet interval has radius
  \(m_b=\lfloor P/(2\cdot3^b)\rfloor\) by repeated tripling inside
  the middle sixth. Again the projected word generates the entire
  even kernel. Indeed \(3^b(2m_b+1)-P\) is nonzero and of absolute
  value less than \(3^b\le3^{b_0}<3(k+1)/2\), smaller than every
  prime divisor of \(P\). The boundary separation is a unit.
* The rotation words \(T(2^i x)\) have period dividing \(k\), by
  sign symmetry. Their sum over a length-\(k\) block is zero.
  Their XOR over odd indices is exactly \(D_2(x)\), since convolution
  by \(\delta+a\) commutes with doubling of inputs, and the odd
  edges \(q_i+q_{i+1}\) cover all \(k\) sites once. Thus of the
  polynomials \(\sum_{i<k} T(2^i x)X^i\), one per nonzero doubling
  orbit, **an odd number have a simple root at one** at every
  composite, by (1). The derivative is the first Pascal moment.
  All vanish identically at a prime. The multiplicity test here
  is on the original spatial rotations, while (4) is on folded time.

## Exact checks and what remains

**FINITE-EXACT.** The [binary checker](../04-computation/experiments/fermat_carry_splitting.py)
builds both words and computes polynomial ranks on \(F_3,F_4\).
The ranks in branch order are \(112,144\) and \(32992,32544\).
The checker also tests full even rank of every indicated raw OR window at both sizes. Each of the 16 individual doubling orbits at \(F_3\) also serves
as a replacement idempotent to check the intersection identity
without assuming tripling stability. For the fold of \(F_5\)
at \(641\), start 1 gives the strings 0001111111 and 1000011111
for the second branch and the edge. The checker tests every
nonzero local start. In this case \(c=10\), \(m=2\).

The [layer count](../04-computation/experiments/fermat_five_weight_layers.cpp)
uses the [certified factors and local signs](fermat-two-thirteens.md)
of \(F_5\) to count every doubling orbit. Since 3 is a nonsquare
modulo 641 and a square modulo 6700417, the occupied subgroup
consists of units square on the second component. Holding the
first component at one representative per orbit and ranging over
the second visits each required orbit once. At first component
zero use the second component for the representative.

| Signed weight | Occupied | Unused units | Nonzero nonunits |
|---|---:|---:|---:|
| 1 | 1 | 0 | 0 |
| 2 | 12 | 17 | 0 |
| 3 | 245 | 258 | 1 |
| 5 | 24,096 | 23,671 | 73 |
| All odd | 16,754,054 | 16,747,390 | 52,437 |

The same program sums the projected window independently at
\(m+j\) by taking the parity of squares modulo 6700417 in
\([j,2m+j]\) and excluding multiples of 641. For all
\(-640\le j\le639\) it verifies (5) and obtains \(\ell=5\)
in (6), first attained at \(j=-1\).

Even the first two odd layers already cancel on the occupied
subgroup here. At weight five the unused units and nonunits both
give odd counts. The full odd sum distinguishes the two. This
is a boundary case for extrapolating from the two thirteens
at weight two.

    python3 -B 04-computation/experiments/fermat_carry_splitting.py
    c++ -O3 -std=c++17 04-computation/experiments/fermat_five_weight_layers.cpp -o /tmp/fermat-five-layers
    /tmp/fermat-five-layers

**OPEN.** To exclude every further prime it suffices to prove
\(\pi(aG_2)=0\) for every \(n\ge33\) directly from the squaring
piles and the carry rule. The proof of that equality above uses
at least two prime components. Formula (4) likewise needs a proper
component to fold onto. The rank and support computation (3)
has no such hypothesis and is compatible with either outcome.
