# Moving the two flip sites along the actual digit word

**FINITE-EXACT.** For \(F_5\) move the two sites in the
[four-value test](fermat-27-synthesis.md#the-four-evaluations) from
\(1,27\) to \(x,27x\). Over the 67,004,160 unit doubling orbits,
the four values in the order \(00,10,01,11\) have this distribution.

| Four values | Count |
|:---:|---:|
| 1110 | 16,751,492 |
| 1101 | 16,750,844 |
| 1011 | 16,750,844 |
| 1000 | 16,750,980 |

The case \(x=1\) belongs to the last class. A single flip at
\(x\) changes the unmodified answer 33,501,824 times, exactly
256 fewer than half. The six tripling cycles show a further
distinction. Five have the maximum possible cyclic rank for
the first derivative. The cycle of **19** loses four dimensions.
A family that moves the site and translation together recovers
full column rank on **every** cycle, including 19.

## One flip and a second direction

**PROVED.** Write \(k=2^n,\ n\ge3,\ Q=2^k,\ P=Q+1,\ H=\langle2\rangle\),
\(L=Q/(4k),\ y=3^{L/2},\ z=y^2,\ B=y^4,\ u=27\) modulo \(P\).
Use the actual height \(h(t)=\operatorname{popcount}(t-1)\bmod2\)
on positive representatives. For \(q(t)=h(t)+h(yt)\) put
\[
 K_w(h)=\sum_{tH\ne0} q(t)\big(q(wyt)+q(wyzt)\big).
\]
The sum includes nonunits. Write \(e_x=1_{xH}\). In this note
the moving sites \(x\) are units. All sums of bits are binary.

At a composite let \(b=\operatorname{ord}_P(y)\), odd by the
[order dichotomy](fermat-27-synthesis.md#composite-case-and-the-two-flips).
Assume \(b>1\). Put \(\tau(t)=h(t)+h(Bt)\).
For \(w=u z^i\), the first difference is
\[
 d_w(x)=K_w(h+e_x)+K_w(h)
       =\tau(wx)+\tau(w^{-1}B^{-1}x).                         \tag{1}
\]
In fact the unit orbits can be represented by complete cycles of
powers of 3 since \(\langle3\rangle\cap H=\{1\}\). On those
representatives expand both factors of \(K_w\) and shift the
indices of summation. The unit contribution is
\(\sum_t h(t)(h(wt)+h(wBt))\). Neither \(w\) nor \(wB\)
belongs to \(H\), as both are odd powers of 3 and 3 has even
order. There is no diagonal term at a flip. The four neighboring
values give (1), and changes of representatives cancel in the
two height differences.

For \(w=u\) the mixed difference at \(x,ux\) is one by the
[four-value law](fermat-27-synthesis.md#composite-case-and-the-two-flips).
Hence the four values are
\[
  K_u(h)+(0,d_u(x),d_u(ux),1+d_u(x)+d_u(ux)),
\]
adding the same bit to all positions. The middle two counts
must agree by the permutation \(x\mapsto ux\).

## An exact cancellation and pairwise near balance

Take the \(b\)-periodic family
\[
 A_i(x)=K_{u z^i}(h+e_{z^i x}),\qquad k_i=K_{u z^i}(h),
 \qquad v=u^{-1}B^{-1}.
\]
Equation (1) becomes
\[
              A_i(x)=k_i+\tau(vx)+\tau(B^i ux).               \tag{2}
\]
The XOR of the \(k_i\) over the period vanishes by telescoping
the two translated \(q\)'s. Therefore
\[
  \bigoplus_{i=0}^{b-1} A_i(x)=\tau(vx),\qquad
  G_j(x):=\bigoplus_{i=0}^{2j-1}A_i(x)=c_j+h(ux)+h(B^{2j}ux), \tag{3}
\]
where \(c_j=\bigoplus_{i=0}^{2j-1}k_i\). Thus the XOR of just
two neighboring first differences \(d_u(x),d_{uz}(zx)\) equals
\(h(ux)+h(y^8ux)\). In a prime case all \(A_i\) are one by
the prime formula for odd powers of 3. If \(y=1\) they are
all zero. Both cases give zero for every even prefix.

For a composite with \(b>1,\ n\ge33\), set
\[
            \epsilon=270/\sqrt k+(1+\log k)/k<0.003.
\]
For any distinct \(0\le i,j<b\), the bit \(G_i+G_j\) has
absolute sign bias at most \(\epsilon\) on unit doubling orbits.
Indeed \(B^{2(j-i)}\) is a nonidentity odd-order unit, hence
outside \(H\). The [uniform dilation estimate, Section 4](fermat-carry-uniform.md#4-back-to-the-actual-clock)
applies to **every** unit outside \(H\), including squares. Its
unit restriction costs at most the displayed second term in
sign bias. Doubling does not change the bit and all unit orbits
have equal size. This also applies to the full-period XOR \(\tau(vx)\).

Taking \(i=0,j=1\) shows that the two aligned first differences
disagree on more than 49.85 percent of sites. Thus at least one
of the two translations has a nonzero first difference on more
than 24.925 percent of sites. For distinct **positive** \(i,j<b\),
each of the four joint probabilities for \(G_i,G_j\) is within
\(3\epsilon/4<0.00225\) of \(1/4\), by expanding both indicators.
In particular the sign matrix with columns \((-1)^{G_j}\),
including \(G_0=0\), has real rank at least
\(b/(1+(b-1)\epsilon^2)\) by applying Cauchy–Schwarz to the
eigenvalues of its normalized Gram matrix. These conclusions
use the composite branch with nontrivial \(y\). They do not
force that branch.

## The exceptional cycle at 19

**FINITE-EXACT.** At \(F_5=641\cdot6700417\), the unit doubling
orbits split into six cycles represented by \(a3^i\), with
\(r=11167360=128b,\ b=87245\), and \(0\le i<r\).
Here \(B=3^s\), \(s=2L\bmod r=104704\).
Set
\[
    F_a(T)=\sum_{i=0}^{r-1} h(a3^i)T^i,\qquad
    D_a(T)=\sum_{i=0}^{r-1} d_u(a3^i)T^i .
\]
The digit data give the following counts of
\((d_u(x),d_u(ux))\), and the final column is the monic gcd
of \(F_a\) with \(1+T^b\).

| \(a\) | 00 | 01 | 10 | 11 | gcd |
|---:|---:|---:|---:|---:|:---|
| 1 | 2795851 | 2790613 | 2790613 | 2790283 | \(1+T\) |
| 5 | 2790898 | 2793026 | 2793026 | 2790410 | \(1+T\) |
| 7 | 2791219 | 2791459 | 2791459 | 2793223 | \(1+T\) |
| 11 | 2792106 | 2791814 | 2791814 | 2791626 | \(1+T\) |
| 19 | 2791018 | 2791056 | 2791056 | 2794230 | \(1+T^5\) |
| 25 | 2790400 | 2792876 | 2792876 | 2791208 | \(1+T\) |

In the ring modulo \(1+T^r=(1+T^b)^{128}\), (1) gives
\[
 D_a(T)=T^{-3-s}(1+T^s)(1+T^{s+6})F_a(T).
\]
The first binomial saturates the root 1 and no other root,
since \(\gcd(s,r)=128\). The second has multiplicity two at
the five fifth roots, with \(\gcd(s+6,r)=10\). Their combined
gcd degree is \(128+2\cdot4=136\). At 19 the additional
factor occurs exactly once at the four nontrivial fifth roots,
since
\[
          F_{19}(T)\bmod (1+T^{10})=T^3(1+T^5).
\]
Consequently the binary ranks of the cyclic shifts of \(D_a\)
are \(r-136=11167224\) for five cycles and
\(r-140=11167220\) for 19. Indeed the ideal of cyclic shifts
has codimension the gcd degree with \(1+T^r\). A change of
doubling representative rotates the cycle or adds the constant
word, which does not change these conclusions.

## Full binary rank with the moving translation

**FINITE-EXACT.** The \(b=87245\) functions \(A_i\), \(0\le i<b\),
are independent over \(\mathbb F_2\) even modulo constant functions
on **each** of the six cycles.

Suppose a combination with coefficients \(\alpha_i\) is constant.
Write \(J=\sum_i\alpha_i\) and \(R(X)=\sum_i\alpha_i X^i\).
By (2) the polynomial
\[
      T^{-3}(1+T^{-s})F_a(T)
                   \left(JT^{s+6}+R(T^{-s})\right)            \tag{4}
\]
is a constant word modulo \(1+T^r\). Such a word vanishes
to order at least 128 at every nontrivial \(b\)-th root.
At a primitive \(b\)-th root the factors outside the parentheses
are units. The term \(R(T^{-s})\) is constant through local
degree 127 because \(128\mid s\). But \(T^{s+6}\) has a
nonzero local degree-two term since \(s+6\equiv2\bmod4\).
Therefore \(J=0\). Now at every nontrivial \(b\)-th root
the outside product has multiplicity at most one, even at
the exceptional cycle. Thus \(R(T^{-s})\) vanishes at all
those roots. As \(\gcd(s,b)=1\), this covers all nontrivial
\(b\)-th roots for \(R\). Also \(R(1)=J=0\). Its degree is
below \(b\), so \(R=0\).

## Reproduction

Run the [checker](../04-computation/experiments/fermat_flip_sites.cpp).

```sh
clang++ -O3 -std=c++17 04-computation/experiments/fermat_flip_sites.cpp -o /tmp/fourf-check
/tmp/fourf-check
```

The checker establishes \(3^r=1\) and excludes shorter returns
to \(H\) by testing \(r/d\) for every prime \(d\mid r\).
The six representatives have distinct values of
\(a^{(6700417-1)/6}\bmod6700417\), a quantity unchanged by
2 and 3. Counting now exhausts the units. The two nonunit axes
enter separately in the four global product counts
\(16777669,16781030,16777967,16781449\). Their parities
give \(k_0,k_1,k_2,k_3=1,0,1,1\). The checker obtains counts
\(16751092,16751286,16751092,16750690\) for the four ordered
pairs \(G_1,G_2\) in lexicographic order. The gcd calculation
first folds digit positions modulo \(b\), then uses binary
polynomial division. No earlier word file is required.

<details>
<summary>Exact output and SHA-256 checksums</summary>

```text
cycle 1 gcd bits 3 pairs 2795851 2790613 2790613 2790283
cycle 5 gcd bits 3 pairs 2790898 2793026 2793026 2790410
cycle 7 gcd bits 3 pairs 2791219 2791459 2791459 2793223
cycle 11 gcd bits 3 pairs 2792106 2791814 2791814 2791626
cycle 19 gcd bits 33 pairs 2791018 2791056 2791056 2794230
cycle 25 gcd bits 3 pairs 2790400 2792876 2792876 2791208
global product counts 16777669 16781030 16777967 16781449
ordered tuples
1110 16751492
1101 16750844
1011 16750844
1000 16750980
prefixes G1,G2 16751092 16751286 16751092 16750690

c24ca8b8c7a444402e8450919a68aa5c6c831bb0296a8ab29efca30e2096ff83 fermat_flip_sites.cpp
b451feeb43663d71d763e5658b8ded8518aa86966fd8487c1f701dfae8bbf96d stdout
```

</details>
