# Two marked doubling orbits, a quadratic carry test, and the two roles of 27

**PROVED.** The [three long carry blocks](fermat-carry-high-moments.md)
can be combined in pairs with a translate by 27. Four evaluations,
varying the binary height only on the doubling orbits through **1
and 27**, distinguish a prime from a composite. At a prime all four
bits must equal one. At a composite at least one is zero. No
factorization is used to define these bits.

**OPEN.** Prove one zero at every \(n\ge33\). The four evaluations
are global sums, not four individual starts. The proof explains why
they work, but has not forced a zero without a composite hypothesis.
There is no speed claim.

## Fresh predictions and results

Before updating the checkout from `ba347a7d4e`, I predicted
two four-letter rotation classes, vanishing quadratic sums on
one class, and a cubic read of the weight-three class. I also
predicted that a second direction could break this cancellation,
that the next bit of an integer count would recover a shorter
carry, and that increasing spatial degree on the powers of two
would continue the recovery. I expected the original four-point
block to run out of rank around \(F_{12}\) and proposed varying
the initial displacement of that same branch. Here are the
distinctions that survived.

* **PROVED.** The four-letter prediction holds under the prime
  hypothesis. The cubic read depends on the choice of flipping
  height. Mixing in 27 gives a quadratic read independent of that
  choice at a prime. The change of this read under two flips
  detects a failure of the four-step return.
* **PROVED.** [Centered odd windows](fermat-centered-carry-products.md)
  recover the original height pairing. A product using multipliers
  27 and 243 suffices at the anchor. The alternative fourth-power
  calculation needs the second digit across orbit pairs.
  [Grid rigidity](fermat-carry-grid-rigidity.md) limits even arbitrary
  Boolean degree under a separated control. Our four-step return
  below deliberately violates the separation assumption.
* **PROVED.** The [Pascal product](fermat-pascal-height.md)
  gives an explicit decoder through \(n\) additional squarings.
  For the ordinary displacement, the [first ambiguity](fermat-carry-observation-depth.md)
  of a hidden label is exactly the first marked Nim bit.
  At this first loss an actual collision with distinct columns
  would itself certify a nonzero anchored minor.
* **FINITE-EXACT.** The earlier four points have rank four on
  the six listed axes at \(F_{12}\). The first complete miss on
  the sampled coordinates is \(F_{14}\). A [later six-point run](fermat-27-six.md)
  on the same trajectory attains all available ranks at the
  26 sampled indices. At \(F_{12}\), [changing six prime coordinates](fermat-27-switch.md)
  realizes all 32,768 off-diagonal changes with the same first 28
  branch exponents.
* **PROVED.** [Varying a square multiplier](fermat-27-family.md)
  in the displacement gives rank \(\omega(P)-1\) in exactly that
  many points of a single near-doubling branch at every composite
  in scope. The seed depends on the modulus. At \(n\ge33\) a first
  edge can be required to hit, using two points if the rank is one.

## The four evaluations

Put \(n\ge3,\ k=2^n,\ P=2^k+1,\ H=\langle2\rangle\), and
\[
 L=2^k/(4k),\qquad y=3^{L/2},\qquad z=y^2,\qquad u=27
 \pmod P .
\]
Write \(X\) for nonzero residues up to multiplication by \(H\),
including nonunits. Sum over \(X\) in \(\mathbb F_2\) with \(\pi\).
Take \(h(x)=\operatorname{popcount}(x-1)\bmod2\) on positive
representatives. The argument works for any height satisfying
\(h(2x)=h(x)+1\). Define
\[
 q(x)=h(yx)+h(x),\qquad R(x)=q(x)+q(zx),\qquad
             K(h)=\pi\big(q(x)\,R(uyx)\big).
\]
Both \(q,R\) descend to \(X\). With the actual height, \(q\) is
the XOR over \(L/2\) successive [Rule 90 tripling weights](fermat-rule90-tripling.md).
The factor \(u\) advances three ordinary tripling steps. On
doubling orbits this is also the action of \((3/2)^3\), the
three-step evolution of the displacement \(v+1\) on the odd branch
\(v\mapsto(3v+1)/2\). This explains the multiplier 27. The
success of the particular integer seed 27 is a separate finite
statement.

The [rotation bound](fermat-27-rotation-gap.md) connects these
uses of 27 at the level of the actual digits. Under the prime
hypothesis it excludes long constant runs at the odd powers of
\(y\) in the product at every one of the 42 trajectory sites.
It also covers every rotation through 128 consecutive triplings.

For bits \(a,b\), use \(h_{ab}=h+a1_H+b1_{27H}\), flipping
the indicated whole orbits. The four-value law is
\[
\begin{array}{c|c}
  \text{case}&(K(h_{00}),K(h_{10}),K(h_{01}),K(h_{11}))\\ \hline
  P\text{ prime}&(1,1,1,1)\\
  P\text{ composite},\ y=1 &(0,0,0,0)\\
  P\text{ composite},\ y\ne1 &\text{odd total weight}.
\end{array}                                                    \tag{1}
\]
Thus the all-ones tuple is equivalent to the vanishing of the
**entire** [minor table through 3](fermat-height-pairing.md).
A zero allows the [quadratic family](fermat-27-family.md) to be
invoked. This is an existence implication. The zero itself
does not specify the two labels of the minor.

### Prime case and the first nonlinear read

At a prime, 3 generates the units since its Jacobi sign is negative
and the group order is a power of two. On \(X\), multiplication by
\(y\) has period four, and \(y^4\) is an odd power of 2. Hence
\[
       \sum_{j=0}^3 q(y^jx)=1,\qquad R(yx)=R(x)+1.              \tag{2}
\]
The four bits are rotations of \(1000\) or \(1110\).
On each four-cycle the sums of \(q(x)q(y^j x)\) are zero for
\(j=1,2,3\). In the weight-three case exactly two positions
contribute for each nonzero lag. The sum of the consecutive
triple product is one precisely for weight three. On any union
of these cycles its **integer** count is therefore
\((\#\text{ones}-\#\text{cycles})/2\).
Changing a height at one site flips two neighboring bits. By
choosing two zero bits on a weight-one cycle one can switch its
class. This cubic read is sensitive to the height.

There are \(L/2\) cycles in \(X\), an even number. Thus
\(\pi(q)=0\) and \(\pi(qR)=0\). For any unit \(v\), set
\(D_v(x)=h(vx)+h(x)\). Then
\[
 \begin{aligned}
 \pi\big(q(x)R(vyx)\big)
   &=\pi\big(q(x)(R(x)+R(vx))\big)\\
   &=\pi\left(q(x)\sum_{j=0}^3D_v(y^jx)\right)
     =\pi(D_v).
 \end{aligned}                                                 \tag{3}
\]
The last identity uses (2) after reindexing. The final map is a
multiplicative character in binary notation. At 3 it is one,
by telescoping on the single orbit of 3 in \(X\) with final
multiplier \(3^{2L}\) an odd power of 2. Therefore (3) is the
nonsquare bit. In particular \(v=27\) gives one for all four
heights. Any odd power of 3 works in place of 27 in (1).

There is a direct weighted version of the middle equality. If
\(w_s=C_s+C_1\) is a height row, then it is invariant under \(y\),
which is a square. Whenever (2) holds,
\[
       \pi\big(w_s q(x)(R(x)+R(t^2x))\big)=B(s,t)
\]
for every unit \(t\). Thus mixed quadratic products can recover
a linear height entry even when the individual long blocks are
invisible to that row. In this identity the named translation
by \(t^2\) supplies information beyond the long multiplier alone.

### Composite case and the two flips

By the [order dichotomy](fermat-carry-moment-ranks.md#1-the-block-recursion-and-the-two-lifts)
the order \(r_3\) of 3 at a composite satisfies
\(4k\mid r_3,\ r_3<L\) and \(\langle3\rangle\cap H=\{1\}\).
Consequently \(y\) has odd order, as does \(z\). If \(y=1\)
the function \(q\) vanishes for every height. Otherwise
\(y^4\notin H\), and \(u^2\notin H\langle y\rangle\) because
the order of \(3^6\) is even and the intersection is trivial.

Use \(Y,U\) for the permutation operators on orbit functions
induced by multiplication by \(y,u\). In this paragraph \(Y\)
is an operator, not the pile indeterminate. Write \(e_v=1_{vH}\).
The XOR of the four answers in (1) is the mixed second difference
of a quadratic polynomial. All linear terms cancel. Since flipping
\(e_v\) changes \(q\) by \((1+Y)e_v\), the mixed coefficient is
\[
 \langle e_1,U(1+Y^4)e_u\rangle+
 \langle e_u,U(1+Y^4)e_1\rangle,\qquad
                    \langle f,g\rangle=\pi(fg).               \tag{4}
\]
Indeed \((1+Y^{-1})Y(1+Y^2)(1+Y)=1+Y^4\).
The first term is \(1+[y^4\in H]=1\). The second is
\([u^2\in H]+[u^2y^4\in H]=0\). This proves (1).

The same calculation at \(x,27x\) for any unit \(x\) gives the
same coefficient. It also indicates the obstruction. A proof
that the two flips have odd interaction for the actual multiplier
would already have to separate \(y^4\) from the rotations.
The calculation locates that equality exactly.

## The actual unmodified word

Using only the unmodified height, put
\[
              a_i=\pi\big(q(x)R(27z^i x)\big).
\]
At a prime every \(a_i=1\) by (2) and (3). At a composite the
odd order \(b\) of \(z\) is a period and the XOR of any \(b\)
successive bits is zero. Indeed \(a_i=c_i+c_{i+1}\) with
\(c_i=\pi(q(x)q(27z^i x))\). The cyclic rank of \(a\) at this
period is at most \(b-1\), and a zero occurs in every \(b\)
successive positions. The [order bound](fermat-two-orbit-carries.md#raw-carries-on-a-single-orbit)
gives \(b<L/(4k)\). This unmodified word and the four-flip test
are two different ways to use the same products.

**FINITE-EXACT.** At \(F_3,F_4\) the counts of weight-one and
weight-three cycles within the square class are \((2,0)\) and
\((121,135)\). On the nonsquare class they are \((0,2)\) and
\((124,132)\). Both primes yield (3) for every multiplier.

At \(F_5\) the four evaluations in (1) are **1,0,0,0**.
Here \(b=87245\) and \(K(h)=a_{43623}\) since \(y=z^{(b+1)/2}\).
The unmodified word begins
`01100101010000000010101100011011`.
It has 43,652 ones, 43,593 zeros, and three longest cyclic
runs of 15 ones, beginning at zero-based positions 11319, 35806,
81579. Its word polynomial has gcd \(1+T\) with \(T^{87245}+1\).
Consequently its cyclic translates span the entire even subspace,
of dimension **87244**, by the ideal generated by the word in
the cyclic polynomial ring. In particular 87245 is its least
period. A long string of ones in this read can occur at a composite.

## Reproduction

The [C++ computation](../04-computation/experiments/fermat_27_five.cpp)
uses GMP and the [Python checker](../04-computation/experiments/fermat_27_necklaces.py)
uses the standard library. On this checkout run

```sh
clang++ -O3 -std=c++17 -I/opt/homebrew/include \
  04-computation/experiments/fermat_27_five.cpp -L/opt/homebrew/lib -lgmp \
  -o /tmp/nm27full
/tmp/nm27full > /tmp/nm27full-checked
python3 -B 04-computation/experiments/fermat_27_necklaces.py /tmp/nm27full-checked
```

All 67,108,864 doubling orbits at \(F_5\) enter exactly once.
Use \(P=641\cdot6700417\). For nonzero first coordinate fix a
doubling representative modulo 641 and run over every lift. For
first coordinate zero use 641 times a representative on the
second axis. The program computes the first 32 product counts
directly. Separately it partitions the orbits into 2, 6 and 768
cycles of \(z\) of lengths 5, 17449 and 87245 respectively.
On each cycle it multiplies the reversed first word by the second
as integers in base \(2^{24}\), then folds the coefficients at
the cycle length. No coefficient reaches the base. This computes
all circular correlations exactly. The direct and folded counts
agree before reduction modulo two. Only the sites touched by a
flip need updating for the four-value test.

The SHA-256 of the C++ source is
`b995fd11f48c31ffc03ec64f20672c535d1f934ea1826fb50b9e06c5c71b2a38`.
The complete period is the last line of the generated output file,
whose SHA-256 is
`cb132e6b2c1a61ba5562e8284a0bec50e83833f8b13bb569c31fbda71c53af1e`.

<details>
<summary>Exact output and SHA-256 checksums</summary>

```text
F 3 four settings [1, 1, 1, 1]
F 3 weights 1,3 by sign [(2, 0), (0, 2)] mixed shifts 16
F 4 four settings [1, 1, 1, 1]
F 4 weights 1,3 by sign [(121, 135), (124, 132)] mixed shifts 2048
F 5 four settings [1, 0, 0, 0]
orbits 67108864 q ones 33555154 odd four-blocks 33551014 D27 ones 33554821
01100101010000000010101100011011
ones 43652 zeros 43593 longest cyclic ones 15 first begins 11319
longest starts [11319, 35806, 81579] cyclic rank 87244

7588d2e952895bfffdbad7a6825a83814658759129274559ae17b5dac1b81ed7 fermat_27_necklaces.py
05ddc5a37b6d127d18429109ba53170c9ac2a5023b528e37aa60bc5ba5fdda54 stdout
```

</details>
