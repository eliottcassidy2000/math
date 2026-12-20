# Three unit sites for a prescribed carry comparison

**PROVED.** Let \(n\ge3,\ k=2^n,\ m=k/2,\ Q=2^k,\ P=Q+1\) and
\(H=\langle2\rangle\bmod P\). For positive representatives of
nonzero residues set \(h(x)=\operatorname{popcount}(x-1)\bmod2\).
For a unit \(a\) put
\[
       b=a^{-1},\qquad D_a(r)=h(ar)+h(r).
\]
Suppose at most one \(j\bmod 2k\) is forbidden, with
\(2^j+b\) a unit for all other \(j\) whenever \(a\notin H\).
The selector below gives **at most three unit sites**, including
\(1,b\), satisfying
\[
  \boxed{\quad D_a=0\text{ on the selected sites}
   \quad\Longleftrightarrow\quad a\in\langle4\rangle
   \quad\Longleftrightarrow\quad D_a=0\text{ everywhere}.\quad} \tag{1}
\]
It inspects the binary words of \(a-1,b-1\) and uses a local
valuation parity in one case. Keeping a fourth site removes that
valuation test. The addresses depend on the multiplier and may
be large. Computing the multiplier and inspecting its digits are
part of the work.

The [prescribed carry list](fermat-prescribed-carry-test.md)
used \(3k+2\) sites and had a unit-only guarantee for fewer than
34 distinct prime divisors after a further list. A signed
perturbation now resolves the paired case on units **regardless
of the number of prime divisors**. It gives many simultaneous
witnesses even when the initial digit test yields no disagreement.

## The prescribed multipliers

Use \(L=Q/(4k),\ y=3^{L/2},\ z=y^2,\ c=y^4,\ J=1+2^m\).
To compare \(h(Ar)+h(r)\) with a proposed bit \(\delta\), absorb
the proposal by setting \(a=2^\delta A\). Then \(D_a\) is the
error bit because \(h(2x)=h(x)+1\). Three applications are

| \(A\) | Proposed bit | Index to avoid modulo \(2k\) |
|---|---|---|
| \(z/J\) | \(h(z/J)\) | none |
| \(c\) | 1 | \(k-1\) |
| \(c^2\) | 0 | \(k\) |

The first row yields starts \(r/J\) for the original comparison
\(h(zu)+h(Ju)\). All rows pass at a prime. Indeed
\(z\in JH\) and \(c\) is an odd power of two by the
[orientation theorem](fermat-early-pepin.md). At a composite,
\(y\) has odd order by the
[order dichotomy](fermat-carry-moment-ranks.md#1-the-block-recursion-and-the-two-lifts).
Every prime \(p\mid P\) gives 2 order \(2k\) and \(J^2=2^{m+1}\)
there. Thus every element of \(JH\bmod p\) has order \(4k\).
For \(A=z/J\), reduction of \(a\) into \(H\bmod p\) is
impossible. For \(A=c,c^2\), a failure of the unit condition
forces \(2^{j+\delta}A=-1\bmod p\). The odd order forces
\(A=1\bmod p\) and \(j+\delta=k\bmod2k\).

Consequently the first two rows each detect compositeness.
In the second row even \(c=1\) fails at \(r=1\).
The third row detects exactly the composites with \(y\ne1\).
In all cases nonunits may be omitted from the selected list,
since in the rotation case an incorrect proposal already fails
at 1.

## Choosing the site from a transition

The first two sites test \(h(a)\) and \(h(b)\).
Assume both are zero. The following argument refines the
[reversed-pair lemma](fermat-prescribed-carry-test.md#1-the-first-list-forces-reversed-pairs).
Let
\[
 x_j=2^ja,\qquad t_j=2^{-j}b,\qquad
 T_j=v_2(x_j)\bmod2,\qquad V_j=v_2(t_j)\bmod2
\]
using positive representatives. For \(a\notin H\), at each
allowed index,
\[
 D_a(2^j+b)=h(a)+h(b)+j+T_j+V_j .                            \tag{2}
\]
Indeed \(h(u+1)+h(u)=1+v_2(u)\bmod2\) away from \(-1\).
Neither valuation sequence has consecutive ones. Doubling
either increases the valuation by one or crosses the modulus
and gives an odd representative.

Read \(a-1,b-1\) from most significant to least significant
bit in consecutive pairs padded to width \(k\). The low bits of
\(x_1,\ldots,x_k\) are exactly those of the first word in that
order, by the binary expansion of \(a/P\). They repeat with
complement in the next \(k\) positions. The same holds in the
forward orbit of \(b\).

* If the first word has a mixed pair \(01\) or \(10\), it has
  at least two because \(h(a)=0\). Each gives one even index
  \(j\) with \(x_{j-1}\) odd and \(x_j\) even, choosing between
  the pair endpoint and its shift by \(k\). Take an allowed
  such \(j\). Then \(T_j=1\). If \(V_j=0\) use the site
  \(2^j+b\). Otherwise both sequences are one at \(j\),
  so both vanish at the two neighbors. Take either allowed
  neighbor in place of \(j\). Equation (2) gives a one. A
  mixed pair in the second word works identically with
  \(V_j=1\), reversing the index. One may simply retain both
  the chosen index and one allowed neighbor. The addresses
  then require no valuation parity.
* Suppose the two words consist of pairs
  \(\lambda_s\lambda_s,\ \mu_s\mu_s\), with \(1\le s\le m\).
  At \(j=2s-1\), (2) gives
  \(D_a(2^j+b)=\lambda_s+\mu_{m+1-s}\). Indeed each run of
  even representatives in the forward orbit starts at valuation
  one on an odd index. Thus \(T_j=1-\lambda_s\), and reversal
  with complementation gives \(V_j=\mu_{m+1-s}\).
  The same disagreement occurs at \(j+k\), so if these words
  fail reversal we can choose an allowed witness.

In the first case the three selected bits XOR to one, even if
the preliminary heights are unknown. If a lone mixed pair would
force a forbidden index, the preliminary height of that word is
already one. A reversal of the paired words is the remaining case.

## A signed bank of unit witnesses in the paired case

Write the words in base four, so every digit is 0 or 3. Rotation
by 4 shifts the digits with complementation across the seam.
Extend the pair bits by complementation after \(m\) positions.
Let \(w\) be the number of changes across \(m\) successive
boundaries. It is odd. If \(w=1\), a rotation makes the word
constant and \(a\in\langle4\rangle\). Otherwise \(w\ge3\).
The \(w\) successive run lengths sum to \(m\), since the
change indicators have period \(m\).

Choose a shortest run and rotate so it becomes a trailing run of
\(r\) threes, using negation if needed. Thus for some \(j\)
\[
 x=4^j a,\quad t=4^{-j}b,\quad
 x-1=\sum_{i=0}^{m-1}3\lambda'_i4^i,\quad
 t-1=\sum_{i=0}^{m-1}3d_i4^i,\quad d_i=\lambda'_{m-1-i}.
\]
The opposite rotations preserve reversal. Here \(r\le m/w\),
\(\lambda'_0=\dots=\lambda'_{r-1}=1,\ \lambda'_r=0\),
and \(\lambda'_{m-1}=1\) because the complemented preceding
digit at the seam is zero. Both words therefore start and end
in a three. In particular
\(d_{m-r-1}=0\) and \(d_{m-r}=\dots=d_{m-1}=1\).

**Claim.** Every one of the following \(m-r\) sites has the
following actual popcount values.
\[
 \sigma_l=2d_{l-1}-1,\qquad
 u_l=1+3t+\sigma_l4^l,\qquad
       (h(u_l),h(xu_l))=(0,1),\qquad 1\le l\le m-r.           \tag{3}
\]
As \(D_x=D_a\), these are all disagreements. The signs matter.

First, \(1+3t\bmod P\) has word
\[
             3t-2P=2+\sum_{i=1}^{m-1}(d_i+2d_{i-1})4^i .
\]
Its popcount is odd because \(d_0=d_{m-1}=1\).
When \(d_{l-1}=1\), adding \(4^l\) changes successive digits
\(3\to0\) and then \(2\to3\). The stopping zero of the \(d_i\)
exists at or before \(m-r-1\). When \(d_{l-1}=0\), subtracting
\(4^l\) changes successive digits \(0\to3\) and then \(1\to0\).
The stopping one exists at or before \(m-r\). Neither operation
wraps and each changes parity once. This proves the first bit.

Next set \(v=\sigma_l4^lx\bmod P\). By reversal and the sign
choice, \(v-1\) is paired with its lowest base-four digit zero.
Indeed the lowest digit before the sign choice is
\(3(1-d_{l-1})\). The word \(E=x+3-1\) has low digit 2,
zeros through index \(r-1\) above it, digit 1 at \(r\), and
paired digits elsewhere. There is no overflow in forming \(E\).
The integer \(x+3+v\) is \(0\bmod4\), so it cannot equal \(P\).
For the word of its residue add \(E\) and \(v-1\) with initial
carry one if \(x+3+v<P\) and zero otherwise. In both cases the
terminal carry differs from the initial one.

For two digits in \(\{0,3\}\) the popcount parity of the output
digit is the XOR of incoming and outgoing carries. There are two
exceptions here. At position zero the inputs are 2 and 0, so
the outgoing carry is zero and the formula is off by one.
The carry stays zero up to position \(r\), where the inputs are
1 and either 0 or 3. The formula is again off by one. These two
corrections cancel, leaving the XOR of endpoint carries, which
is one. Since \(xu_l=x+3+v\bmod P\), this proves (3).

For each prime \(p\mid P\), the signed powers
\(\sigma_l4^l\) are distinct modulo \(p\) as 4 has order
\(k=2m\) and \(-1=4^m\). Thus at most one site per such prime
can be a nonunit. Since \(\omega(P)\le k/(n+2)\) by the spacing
\(p\ge4k+1\), the number of unit witnesses among (3) is at least
\[
       m-r-\omega(P)\ \ge\ k/3-k/(n+2)>0 .
\]
Pick the first site coprime to \(P\) by gcd. This completes (1)
without requiring the inverse constraint to exclude the formal
paired patterns.

## First derivatives at the two phases of 27

Use \(K_w\) from the [quadratic carry product](fermat-27-synthesis.md#the-four-evaluations)
with translation \(w\), and let \(G_w(s)\) be its change under
one height flip on the unit orbit \(sH\). Take \(u=27,\ v=27/z\).
For both choices \(w=u,v\),
\[
  G_w(wc s)=F(s)+F(w^2c s),\qquad F(s)=h(s)+h(cs).
\]
Indeed expanding the product gives the four height values at
\(ws,wcs,s/w,s/(wc)\) for a flip at \(sH\), and a constant
\([w\in H]+[wc\in H]\). Both indicators vanish since \(w,wc\)
are odd powers of 3. At a prime this follows from the negative
Jacobi sign of 3, and at a composite from the
[trivial intersection](fermat-early-pepin.md#5-all-orbit-intersections-including-the-collatz-branch)
and the even order of 3. Substituting the indicated flip site
gives the displayed formula. Since \(v^2c=u^2\), taking
\(s=r/u^2\) yields
\[
         G_u(uc s)+G_v(vc s)=h(r)+h(c^2r).                   \tag{4}
\]
Thus after the precheck \(h(c)=1\), any composite forces exactly
one of the two derivatives to be nonzero at one of the at most
three paired sites selected for \(a=c^2\). Indeed the precheck
excludes \(y=1\), and (1) and (4) apply. A prime passes the
precheck and has zero first derivatives at every unit site.

**OPEN.** At the unknown indices the argument does not force
a failed precheck or a selected derivative without assuming
compositeness. In particular the selection is a reduction of the
spatial search, with no reduction in the cost of forming \(y\).

## A stronger obstruction for genuine paired inverses

**PROVED.** Assume the paired reversal above comes from actual
inverse units \(ab=1\bmod P\), with \(a\notin H\). There is
a positive integer \(d\) such that
\[
       m>450d,\qquad w>270d+1,\qquad w\equiv 2d+1\bmod8.
\]
In particular **\(w\ge275\)** and this case is impossible
for \(k\le512\). At \(k=1024\) it would require \(w\ge379\).
These restrictions strengthen the
[real norm bound](fermat-prescribed-carry-test.md#3-a-norm-excludes-the-first-eight-odd-transition-counts).
They are unnecessary for selecting a unit site in (3), which
also works for formal reflected words in the sense of its two
separate digit calculations.

Use the original paired bits \(\lambda_1,\ldots,\lambda_m\)
in most significant order. In the ring
\(\mathcal R=\mathbb Z[T]/(T^m+1)\) set
\[
 E=\sum_{j=0}^{m-1}(1-2\lambda_{j+1})T^j,\qquad
 C=(1-T)E/2,\qquad Z^*=Z(T^{-1}).
\]
The coefficients of \(C\) are integral, with exactly \(w\)
nonzero entries of absolute value one. Expanding by \(3=4-1\)
and using reversal gives \(C(4)=b,\ C(4^{-1})=a\bmod P\).
In detail, the constant coefficient is \(1-\lambda_1-\lambda_m\)
and that of \(T^j\) for \(j>0\) is \(\lambda_j-\lambda_{j+1}\).

Write \(E_0^{\rm ref}=1+T+\cdots+T^{m-1}\). Since
\((1-T)E_0^{\rm ref}=2\), the polynomials
\[
 W=\frac{EE^*-E_0^{\rm ref}(E_0^{\rm ref})^*}{4},
 \quad S=2-T-T^{-1},\quad B=17-4(T+T^{-1})=9+4S
\]
satisfy \(SW=CC^*-1\). In fact \(W\) is integral and symmetric
under the involution. Let \(d_j\) be the Hamming distance of
the sign word \(E\) from its shift \(T^jE\), with sign reversal
at the seam. For \(0\le j<m\) the coefficient of \(T^j\) in
\(EE^*\) is \(m-2d_j\) and that for the reference word is
\(m-2j\). The product of all signs changes by \((-1)^j\) under
the shift, so \(d_j\equiv j\bmod2\). Consequently
\(W_j=(j-d_j)/2\), including \(W_0=0,\ W_1=(1-w)/2\).

The inverse condition makes \(SW\) vanish at 4 modulo \(P\).
Since \(S(4)=-9/4\) is a unit there, \(W(4)=0\bmod P\).
Symmetry also gives \(W(4^{-1})=0\bmod P\). The two
evaluation kernels are the principal ideals generated by
\(4-T\) and \(4-T^{-1}\), as seen by substituting in the
quotient. They are comaximal. Modulo the first generator the
second becomes \(15/4\), a unit since \(P=4^m+1\) is coprime
to 15 for even \(m\). Their product divides \(W\), giving
\[
           W=BU,\qquad CC^*-1=BF,\qquad F=SU,
                      \qquad U,F\in\mathcal R.
\]
Here \(U=U^*\) because \(B\) is symmetric and nonzero at
every complex root of \(T^m+1\). The constant term gives
\[
     0=W_0=17U_0-8U_1,\qquad
     U_0=-8d,\quad U_1=-17d,\quad F_0=2U_0-2U_1=18d
\]
for an integer \(d\). The coefficient at 1 then yields
\((1-w)/2=-257d-4U_2\), proving the congruence.

Average over the \(m\) roots \(\zeta\) of \(T^m+1\), writing
\(\mathbb E\) for this average. It extracts the constant
coefficient. As \(9\le B(\zeta)\le25\) and
\(\mathbb E |C(\zeta)|^2=w\),
\[
    18d=\mathbb E\frac{|C(\zeta)|^2-1}{B(\zeta)}
            \ \ge\ w/25-1/9>0
\]
by \(w\ge3\). Put \(s=|1-\zeta|^2\). Then
\(|C(\zeta)|^2=s|E(\zeta)|^2/4\), \(B(\zeta)=9+4s\),
and \(\mathbb E |E(\zeta)|^2=m\). The concavity of
\(s/(9+4s)\), with weights \(|E(\zeta)|^2/m\) relative to
the uniform average, gives
\[
     18d\le \frac{w}{9+16w/m}-\frac1{25}<\frac m{25}.
\]
This proves the width restriction. For \(m=512\) one must
have \(d=1\), and the same inequality gives
\(w\ge129888/349>372\). The congruence forces \(w\ge379\).

Finally, in the real extension of \(\mathcal R\), the absolutely
convergent inverse
\[
            B^{-1}=\frac1{15}\sum_{j\in\mathbb Z}4^{-|j|}T^j
\]
follows by multiplication. Extend coefficients by
\(W_{j+m}=-W_j\), so \(W_{-j}=W_j\). The triangle inequality
for Hamming distance gives \(d_j\le jw\) for \(1\le j<m\).
Thus \(-W_j\le j(w-1)/2\) on that range. For \(j\ge m\)
the bound is strict by \(|W_j|\le m/2\). Extracting the
constant coefficient of \(B^{-1}W\) gives
\[
       8d=-\frac{2}{15}\sum_{j\ge1}4^{-j}W_j
          <\frac{w-1}{15}\sum_{j\ge1} j4^{-j}
          =\frac{4(w-1)}{135}.
\]
This proves \(w>270d+1\). When \(d=1\), the first permitted
integer is 275. For larger \(d\) the lower bound is stronger.

## Controls

**FINITE-EXACT.** The [checker](../04-computation/experiments/fermat_27_digits.py)
checks both the three-site and four-site versions at every unit of widths 8 and 16, once
with no omitted index and once each omitting \(k-1,k\).
It checks all nonrotation formal reversed pairs of widths 8, 16
and 32 against (3), without assuming they really are inverses,
and tests the three prescribed multipliers for \(3\le n\le12\).

    python3 -B 04-computation/experiments/fermat_27_digits.py

<details>
<summary>Exact output and SHA-256 checksums</summary>

```text
width, selector tests 8 768 {'rotation': 24, 'transition': 736, 'one mixed': 8}
width, selector tests 16 196608 {'rotation': 48, 'transition': 196432, 'one mixed': 128}
width, formal reversals, signed witnesses 8 8 24
width, formal reversals, signed witnesses 16 240 1648
width, formal reversals, signed witnesses 32 65504 979776
F 3 00 00 00
F 4 00 00 00
F 5 001 010 111
F 6 010 010 001
F 7 001 100 010
F 8 010 100 111
F 9 010 100 111
F 10 010 010 111
F 11 010 111 111
F 12 001 100 100

fb4d20f44400bcdfb4ddfda30d32d779b5a320c5b1f66acb05a0cc2d313083f1 fermat_27_digits.py
8ce29e1ba9a4c0501b61fb470ecf40fc4c35ca4563b6325cf29bd1b44a9529c0 stdout
```

</details>
