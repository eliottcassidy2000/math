# Four bits at 1 and 27, two directions and one occupied set

**PROVED.** At every \(n\ge3\) the original question “is at least
one of the four bits zero?” has three other exact forms.

1. With **one bit of local information**, one of two specified
   entries of the original tuple is zero.
2. A new quadratic product has mixed difference **one** at \(1,27\).
   It treats the collapsed and noncollapsed composite cases together.
3. Starting one counter at each residue and squaring all positions
   \(k/4-1\) times, the number of **distinct occupied nonzero sites**
   is odd. The same holds if we start only on units.

The [fixed square counts](fermat-fixed-square-counts.md) give another
test with two Pascal masks at 1 and 27. They use only one squaring
of every positive start in the first half of the residue space.

Each statement is equivalent to compositeness of \(F_n\), and thus
to the existence of a nonzero [carry minor anchored at 3](fermat-height-pairing.md).
**OPEN.** The proofs do not establish any of these statements
uniformly for \(n\ge33\). The support operation in the third test
is nonlinear. Even forming the inputs to the first two costs a
long exponentiation. No speedup of the classical primality test is claimed.

## What the original four bits retain

Work modulo \(P=2^k+1,\ k=2^n\), and put
\[
 Q=2^k,\quad H=\langle2\rangle,\quad J=1+2^{k/2},\quad
 L=Q/(4k),\quad y=3^{L/2},\quad z=y^2,\quad u=27 .
\]
Write \(X\) for **all** nonzero residues modulo doubling,
\(\pi\) for XOR over \(X\), and \(e_x\) for the indicator of \(xH\).
For any height satisfying \(h(2x)=1+h(x)\) let
\(D_v(x)=h(vx)+h(x)\) for units \(v\). The actual height
is \(h(x)=\operatorname{popcount}(x-1)\bmod2\) on positive representatives.

The [original product](fermat-27-synthesis.md#the-four-evaluations)
is \(K=\pi D_y(x)(D_y(uyx)+D_y(uy^3x))\). Order the four offsets
as \(0,e_1,e_u,e_1+e_u\). For the actual height set
\[
 C=27y^4,\qquad \gamma=[n\equiv2\bmod3]+h(C)+h(C^{-1}).
\]
The [rank and bias theorem](fermat-flip-rank.md) gives the following table.
The selected pair always consists of original entries.
No knowledge of the case is needed to select it.

| Case | Original tuple | At offsets \(\gamma e_u,\gamma e_u+e_1\) |
|---|---|---|
| Prime | 1111 | 11 |
| Composite, \(y=1\) | 0000 | 00 |
| Composite, \(y\ne1\) | weight one or three | 01 or 10 |

The distinction between moving the height and moving the arithmetic
is essential. When \(y\ne1\) at a composite, every odd tuple is
attainable by varying the height, even though the actual word at
\(F_5\) is 1000. At a prime even completely arbitrary height choices
cannot force a zero.

## A mixed difference that also sees collapse

Put \(c=z/J\). For an odd positive \(a\), take \(w=3^a\).
Use either sign, with \(v=c^{\pm1}\), and define
\[
      K^\star_{w,v}(h)=\pi D_w(x)D_v(x).
\]
Here \(\partial_s\) denotes taking the difference between heights
\(h\) and \(h+e_s\). Then for every unit \(s\)
\[
 \boxed{\quad \partial_s\partial_{ws}K^\star_{w,v}
                 =[P\text{ composite}].\quad}                    \tag{1}
\]
In particular one can use the original sites \(1,27\), or \(1,3\).

**Proof.** At a prime the [signed predecessor](fermat-double-sign.md)
gives \(c=2^t\), \(t=3k/4+(A_n-1)/2\bmod2k\) with
\(A_n=-(3^{k/2}-1)/(2k)\equiv3\bmod4\) by the
[small recurrence](fermat-early-pepin.md#1-the-two-scales-of-the-same-sequence).
Hence \(t\) is odd and \(D_v=1\) identically. The sum \(\pi D_w\)
is one by telescoping on the orbit of 3 and taking an odd number of
steps, as in the [prime calculation](fermat-27-synthesis.md#the-four-evaluations).
Thus \(K^\star_{w,v}=1\) for every height.

At a composite write \(m=\operatorname{ord}_P(3)\). The
[order argument](fermat-carry-moment-ranks.md#1-the-block-recursion-and-the-two-lifts)
gives \(4k\mid m,\ m<L,\ \langle3\rangle\cap\langle J\rangle=\{1\}\).
As \(J^2=2^{1+k/2}\) generates \(H\), \(J\) exchanges two **different**
tripling cycles on unit orbits. So does \(v\), even if \(z=1\).

Let \(T\) be translation by 3 on orbit functions, \(U=T^a\)
and \(V\) translation by \(v\). A height increment is an ordinary
binary function on \(X\). Expanding the two differences gives the
polar matrix
\[
 \begin{split}
 M&=(1+U^{-1})(1+V)+(1+V^{-1})(1+U)\\
  &=U+U^{-1}+V+V^{-1}+U/V+V/U\\
  &=(UV)^{-1}(1+U)(1+V)(U+V).
 \end{split}                                                     \tag{2}
\]
On just one tripling cycle the principal submatrix is \(U+U^{-1}\)
because the other four terms switch cycles. Each \(w\)-cycle there
has length \(m/\gcd(m,a)\ge4k\). Thus the edge from \(s\) to \(ws\)
has coefficient one, proving (1).

More is true. On the \(4k-2\) fixed sites \(w^j sH,\ 0\le j<4k-2\),
the restriction is the adjacency matrix of a path of even length
in vertices. Its determinant is one by deleting the first pair
recursively. Fix all other heights arbitrarily. The absolute bias
on these sites is exactly \(2^{1-2k}\), by squaring the signed
average and using the nonsingular polar form to kill every
nonzero difference. One prescribed translate of this product cannot
give a constant bit with fewer than \(2k-1\) bits of affine advice.
Indeed on any nonempty advice fiber its direction space would
have to be totally isotropic, of dimension at most \(2k-1\).

**Selecting two entries.** In the same generality let
\[
 \lambda=h(w)+h(1/w)+h(v)+h(1/v)+h(w/v)+h(v/w).
\]
At a composite \(\partial_1 K^\star_{w,v}=1+\lambda\).
The six heights come from varying one factor at a time. Varying
both gives one, since the supports \(\{H,w^{-1}H\}\) and
\(\{H,v^{-1}H\}\) intersect in just \(H\). At a prime the
derivative is zero and \(\lambda=0\) since \(v\) is an odd
rotation. By (1) the values at \(\lambda e_w,\lambda e_w+e_1\)
are opposite at every composite and both one at a prime.

## Reversing the direction removes a gcd

**PROVED.** At a composite take the two unit cycles through \(s\)
and \(Js\). Write \(m=\alpha b\) with \(\alpha\) dyadic and \(b\)
odd. Put \(g=\gcd(b,a),\ g_\pm=\gcd(b,L\mp a)\).
On these \(2m\) sites the nullities in (2) satisfy
\[
 \begin{aligned}
 \dim\ker M_\pm&=\alpha+2+2(g-1)+2(g_\pm-1),\\
 \dim(\ker M_+\cap\ker M_-)&=\alpha+2+2(g-1).
 \end{aligned}                                                   \tag{3}
\]
Thus at \(a=1\) the simultaneous test has no lost modes outside
the root 1. At \(a=3\) only the possible order-three modes remain
there. At \(F_5\), \(b=87245,\ \alpha=128\). For \(a=3\) one has
\(g=g_+=1,\ g_-=5\). Reversal changes the ranks on each pair
from \(22{,}334{,}590\) to \(22{,}334{,}582\). This eight-dimensional
difference is in the operator. The [four-dimensional loss at 19](fermat-19-fold.md)
in the original derivative also uses the specific digit word.

**Proof.** In the ring with \(T^m=1\), adjoining the swap \(J\)
on the two cycles amounts to adjoining \(\epsilon=1+J\) with
\(\epsilon^2=0\). Now \(V=(1+\epsilon)T^{\pm L}\).
Extend scalars to a splitting field. Each \(b\)-th root \(\xi\)
contributes a local ring of dimension \(2\alpha\) with parameters
\(t=T-\xi,\epsilon\), truncated by \(t^\alpha=\epsilon^2=0\).
The scalar extension preserves ranks.

* At 1, \(T^{\pm L}=1\) locally since \(L\ge\alpha\) is dyadic.
  Both products in (2) are units times \(\epsilon(1+U)^2\).
  The rank is \(\alpha-2\) because \(a\) is odd.
* At other roots \(1+V\) is invertible. If \(\xi^a=1\), then
  \(U+V\) is invertible and both kernels are the kernel of
  multiplication by \(t\), of dimension two.
* Otherwise a kernel occurs precisely for \(\xi^{L\mp a}=1\).
  The factor \(U+V\) is then a unit times \(f(t)+\epsilon\)
  with \(f\) vanishing simply since \(L\mp a\) is odd.
  The quotient by this factor imposes \(\epsilon=f(t)\) and
  \(t^2=0\), so its dimension and the nullity are two.
  The two directions cannot both vanish here since the odd
  order of \(\xi\) would divide \(2L\).

This proves (3). The root at 1 is precisely where taking a
square in characteristic two retains an extra order of vanishing.

## A single parity of distinct positions

**PROVED.** Use either all initial residues or just units, and
write \(W_j\) for the set of distinct nonzero positions
\(t^{2^j}\bmod P\) at time \(j\). Work on individual sites here.
For \(p\mid P\) prime set \(r_p=v_2(p-1)\). For every \(j\ge0\)
we have
\[
 \boxed{\quad
 \bigoplus_{x\in W_j}D_{27^{2^j}/2}(x)=|W_j|\bmod2
  =\begin{cases}
    [j\ge\min_p r_p]&\text{all initial residues},\\
    [j\ge\max_p r_p]&\text{units initially}.
  \end{cases}\quad}                                             \tag{4}
\]
Even at a composite, the two readings can change at different
depths. Both equal the bit in (1) at \(j=k/4-1\), by the
[deep-factor cutoff](heraclitus_fermat_deep_2adic_factors_classical_cutoff_20261215.md).
A prime has \(r_P=k\), whereas every proper prime factor of a
composite has \(r_p<k/4\). This is an exact stopping depth for
the stated equivalence, with no assertion of optimality.

To prove the first equality, multiplication by \(27^{2^j}\)
permutes \(W_j\), as multiplication by 27 permutes the input set.
The heights therefore cancel except for one doubling correction
per occupied site. One can also use \(D_{c^6}\) for all
\(0\le j\le k-n-1\), since \(c^6=27^{2L}2^{-3(1+k/2)}\).
The same permutation argument works.

For the second equality use the product over prime powers
\(p^e\Vert P\). The unit image size at this component is
\[
   A_p(j)=p^{e-1}\operatorname{oddpart}(p-1)
                         2^{\max(r_p-j,0)}
\]
by cyclicity of the units at an odd prime power. The product
is odd exactly when every factor is odd. For all initial
residues, at \(j\ge n+2\) all local nonunits map to zero,
as \(e\le k<2^j\). Hence \(1+|W_j|=\prod_p(1+A_p(j))\).
This product is even as soon as one factor is even. At \(j<n+2\)
we have \(j<r_p\) for every component by the
[order of two](fermat-carry-moment-ranks.md#1-the-block-recursion-and-the-two-lifts).
Each nonzero valuation layer in the local image has even
cardinality. Indeed a surviving valuation \(l=2^j v<e\) gives
\(p^l\) times the unit power image modulo \(p^{e-l}\), still
of even size. Including zero makes every local cardinality odd.
This handles repeated factors without assuming squarefreeness.

**A stronger recovery.** If \(U_j\) is the unit support size, then
\[
             \log_2(U_j/U_{j+1})=\#\{p\mid P:r_p>j\}.
\]
Successive drops recover the whole multiset of depths, with
one entry per distinct prime divisor. The two parities in (4)
see only its endpoints.

**Pascal, Nim and near doubling.** For the actual height let
\(f(x)=D_{27}(x)\), the XOR of three consecutive
[Rule 90 tripling weights](fermat-rule90-tripling.md).
With \(Sf(x)=f(27x)\) the summand in (4) is
\[
  1+(1+S)^{2^j-1}f(x)
   =1+\bigoplus_{i=0}^{2^j-1}f(27^i x).
\]
All masks occur because every binary index is a submask of
\(2^j-1\). Replacing \(27\) in \(S\) by \((3/2)^3\) leaves
this equation unchanged since \(f(2x)=f(x)\). This is the
evolution of \(v+1\) after three applications of
\(v\mapsto(3v+1)/2\) modulo \(P\). It imposes no assertion
about the odd steps of an integer trajectory.

The step that cannot be commuted with XOR is taking support.
For example start with one counter at each unit. Before merging,
counting the summand with multiplicity telescopes to the even
number of units at **every** time. After merging, at \(F_5\)
the all-residue nonzero counts at depths \(6,7,8\) are
\(1151644,314087,314087\). The latter two give the required one.
A proof using only the linear Pascal update and the permutation
has lost exactly the information carried by this merge.

## What this gives at an unknown width

At \(n\ge33\) a proof of an odd support at the prescribed time
would suffice. Equation (4) alone goes both ways, so deriving
odd support from an assumed proper divisor would be circular
as a proof of its existence. Two other routes have more precise
stopping points.

* [Three unit probes](fermat-27-digits.md) suffice once the
  multiplier digits are available. The remaining reversed
  inverse pattern would need at least 275 transitions. The
  signed perturbation handles it even if it exists.
* [Small base points](fermat-small-starts.md) give a change of
  an actual first derivative at some moving phase, assuming
  compositeness and enough phases. A restriction to the
  specified phase and a proof without that hypothesis are
  separate tasks. The shift of the base point is essential to
  the present argument.

## Predictions and controls

The starting revision was `f216e106f5`. These were the seven
pre-pull predictions, with their outcomes kept separate.

| Prediction | What survived |
|---|---|
| A transported four-endpoint formula will often miss at a single site. | [Exact formula and counts](fermat-flip-sites.md). Both first changes vanish at 16,751,492 unit orbits at \(F_5\). |
| The kernel has a squared lag and a missing Pascal layer. | The two factors have different lags. The [ten-column fold](fermat-19-fold.md) detects the extra layer at 19. |
| A dyadic overlap and gcds determine the rank. | [Original rank](fermat-flip-rank.md) and (3). A short return alone has not forced a nonzero minor. |
| One shifted comparison can handle the collapsed branch. | The signed predecessor does this in (1). One translated quadratic value still has a rank obstruction. |
| A zero among the first 27 moving phases should follow by telescoping. | **OPEN.** The [period identity](fermat-flip-sites.md) retains an endpoint bit and gives no such 27-step conclusion. |
| Look for a witness with very few set bits or a short prefix. | A small base point under the [phase hypotheses](fermat-small-starts.md). Its binary weight remains uncontrolled. |
| A choice of gauge should reduce the four bits to two. | One local bit suffices. Without it even three adaptive translated queries do not suffice in the [height model](fermat-flip-rank.md). |

**FINITE-EXACT.** The [checker](../04-computation/experiments/fermat_four_bits.cpp)
computes \(K^\star_{27,c}\) on all doubling orbits at \(F_3,F_4,F_5\)
and directly updates the affected terms for all four offsets.
It checks (3) by binary elimination on both directions and the
stacked matrix for \(\alpha=4,8,16,32\), all odd \(1\le b\le25\),
\(L=1024,2048,4096\) and \(a=1,3,5,9\). These are 624 synthetic
paired-cycle cases. For (4) it reads all-residue support directly
through \(j=k\) at \(F_3,F_4\) and via the two coordinate images
through \(j=32\) at \(F_5\).

    clang++ -std=c++17 -O3 -Wall -Wextra 04-computation/experiments/fermat_four_bits.cpp -o /tmp/fermat-four-bits
    /tmp/fermat-four-bits

<details>
<summary>Exact output and SHA-256 checksums</summary>

```text
k 8 product ones 9 four 1111 side 0 selected 11
k 16 product ones 1019 four 1111 side 0 selected 11
k 32 product ones 16782933 four 1011 side 0 selected 10
paired rank cases 624
F5 nonzero sites j=6,7,8: 1151644 314087 314087

76635967445207742776af73bbd563a840c4ec2b3bed0cd45d594a55e38e8de6 fermat_four_bits.cpp
bcf0f3547d61ad14e9a9055ae357f2958e09d80fb8fb5f8bc57b5c6f634ae82b stdout
```

</details>
