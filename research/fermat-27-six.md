# The six-point run of 27 and a fixed set of rows for the height minor

**FINITE-EXACT.** On the accelerated odd Collatz path from 27, the six
consecutive points
\[
 \boxed{319\ \to\ 479\ \to\ 719\ \to\ 1079\ \to\ 1619\ \to\ 2429}
\]
give full rank on all the available coordinates at **26 indices**.
These are \(F_5,\ldots,F_{32}\) excluding \(F_{20},F_{24}\). The
coordinate set consists of the [complete factorizations](fermat-height-labels.md)
at \(5\) through \(11\), and the [38 simple prime divisors](fermat-partial-height.md)
listed across the other 19 indices. At the latter indices we certify
a rectangular rank using explicit rows and these six fixed columns.
The exact rank of the six-by-six table with the same six points on
both sides may be smaller.

Write \(t_i=5\cdot 2^{6-i}3^i-1,\ 0\le i\le5\), in the order above.
These are points 23 through 28, counting 27 as point zero. Every
step in the block divides \(3t_i+1\) by precisely 2. The translated
points \(t_i+1\) all have the same projected sign vector, that of 5.
They would give rank at most one. In the [earlier run](fermat-collatz-minor-paths.md)
\(47,71,107,161\) the translated points have zero projection.
That four-point run still captures four independent coordinates at
\(F_{12}\), but misses the listed coordinate at \(F_{14}\) entirely.

The [quadratic family](fermat-27-family.md) allows the initial
displacement 320 to vary by a square and the block to grow.

## A common multiplier chosen from the columns

**PROVED.** Let \(P=F_n=2^{2^n}+1,\ n\ge3\). Allow repeated factors.
Write \(d=\deg B(3,3)\) in the [height pairing](fermat-height-pairing.md)
and use the top binary read
\[
               D(s,t)=[Y^{2d}]\Delta(s,t)
\]
of the anchored minor. For any list of unit columns \(t_i\), and
any list of distinct known primes \(p\parallel P\), form
\[
 b_p=\eta_p(3),\qquad
 S_{pi}=\eta_p(t_i)+b_p\,j(t_i),\qquad
 j(t)=[(t/P)=-1].
\]
Here \(\eta_p\) is the local nonsquare bit and \(j\) uses the Jacobi
symbol. The entries use no unknown prime factors. For odd \(t_i\),
reciprocity computes \(j(t_i)\) from \(P\bmod t_i\).

Choose \(h_p=1+c_p P/p\) nonsquare modulo \(p\), hence square at every
other prime factor. The [one-prime identity](fermat-partial-height.md)
gives \(D(h_p t_i^{b_p},t_i)=S_{pi}\). This chooses a different
row for different columns. A rank assertion requires a row
that stays fixed.

Suppose \(Sx=b\) over \(\mathbb F_2\). Put
\[
           T=\prod_{i:x_i=1}t_i,\qquad R_p=h_p T^{b_p}.
\]
Then
\[
               \boxed{\operatorname{rank}(D(R_p,t_i))=
                               \operatorname{rank} S .}       \tag{1}
\]
To see this, write \(G=(D(t_i,t_j))_{ij}\), and let \(u\) be the column
of its diagonal entries. Bilinearity in multiplicative labels and
the one-prime identity give
\[
 \begin{aligned}
   (D(h_p,t_i))&=S+b u^{\mathsf T},\\
   (D(R_p,t_i))&=S+b(u+Gx)^{\mathsf T}
                =S\big(I+x(u+Gx)^{\mathsf T}\big).
 \end{aligned}
\]
Symmetry gives \(x^{\mathsf T}Gx=u^{\mathsf T}x\) over the binary
field, so the factor on the right squares to the identity. This
proves (1) without evaluating any entry of \(G\). For every row
with \(b_p=1\) it also gives \(D(R_p,T)=1\).

If \(S\) does not have full row rank, first retain any independent
spanning set of rows, restricting \(b\) as well. The equation
\(Sx=b\) is then solvable. Thus \(\operatorname{rank} S\) always
certifies the same lower bound on the rank of the polynomial
table \((\Delta(R_p,t_i))\) over \(\mathbb F_2(Y)\). Indeed a nonzero
size-\(a\) binary determinant is the coefficient of \(Y^{2da}\) in
the corresponding polynomial determinant, since every entry has
degree at most \(2d\).

## A six-by-six determinant at the twelfth index

**FINITE-EXACT.** In the order of the six known primes in the
[partial-factor checker](../04-computation/experiments/fermat_partial_height.py),
\(b\) is all ones and
\[
 S=\begin{pmatrix}
 1&0&1&1&0&1\\
 1&0&0&1&1&1\\
 0&0&0&1&1&0\\
 1&0&0&0&0&0\\
 0&0&1&1&1&1\\
 1&1&0&0&0&1
 \end{pmatrix}.
\]
Its determinant is one. The unique \(x\) has a one at every point
except 1079. Thus
\[
   T=319\cdot479\cdot719\cdot1619\cdot2429
     =432045464527369,\qquad
   (c_p)=(3,1,6,1,1,2).
\]
The binary determinant for these six \(R_p\) against the six
trajectory columns is one, even though the remaining cofactor is
not used. The [earlier five rows](fermat-partial-height.md#a-complete-graph-at-the-twelfth-index)
used pairs of prime coordinates and gave the rank-four adjacency
matrix of \(K_5\). The common multiplier here lets all six simple
prime coordinates contribute independently.

## What the unknown cofactor can hide

**PROVED.** Let \(r_o\) count the primes of odd valuation in \(P\),
and write \(a=\operatorname{rank}S\), \(g=\operatorname{rank}G\).
Then
\[
                         r_o\ge 1+2a-g .
\]
On the odd-valuation axes the form \(D\) is the dot product
after projection along the sign vector of 3, by the
[top coefficient formula](fermat-partial-height.md). That vector
has odd weight. The quotient is therefore nondegenerate of
dimension \(r_o-1\). By (1) the span of the trajectory columns
there has dimension \(m\ge a\). Its radical has dimension \(m-g\)
and lies in an orthogonal complement of dimension \(r_o-1-m\).
This proves the inequality. In particular at \(F_{12}\) either an
internal pair hits or at least **13** distinct primes occur to odd
valuation.

The distinction is sharp for the available sign data alone. In the
abstract sign model, copy every known simple prime coordinate once
more and append one coordinate with the global Jacobi bits, including
\(j(3)=1\). This respects the known signs and the global parity on
all columns. Every duplicated contribution cancels in the dot
product, leaving a rank-one pairing before anchoring. The internal
\(G\) vanishes. For the six listed primes at \(F_{12}\) this uses
13 formal coordinates. It makes no assertion that the actual
cofactor admits such a completion.

## Scope and reproduction

**FINITE-EXACT.** The score at each index is \(\operatorname{rank} S\).
On a complete list of \(r\) primes it is at most \(r-1\), since
\(v\mapsto v+(\sum_i v_i)\eta(3)\) has kernel the line of \(\eta(3)\).
When that maximum is attained, the anchored table on the points
themselves has rank \(r-1\). On a partial list the target is the
number of listed primes. The six-point run attains all 26 targets.
Six points are necessary for this simultaneous score by \(F_{12}\).

* The least positive odd seed whose path to 1 attains all the
  targets is 27. Its 41 odd terms before 1 contain exactly one
  successful window of six consecutive terms.
* The least positive odd starting point whose **first six**
  odd terms attain all the targets is 79. If all five steps must
  each divide by precisely 2, it is 319. Indeed such starts are
  \(-1\bmod64\) by iterating \(z+1\mapsto3(z+1)/2\). The earlier
  starts \(63,127,191,255\) fail respectively at \(11\), at
  \(12,29,30\), at \(9,12,13,15,30\), and at \(12,13,15\).
* If only a positive score is required at every index, no single
  point of the 27 trajectory suffices. Exactly three unordered
  pairs of its points suffice, namely \(\{107,167\}\),
  \(\{107,283\}\), and \(\{2429,2051\}\). These pairs select columns
  for the rectangular test. Their own mutual minor need not hit.

Run the [checker](../04-computation/experiments/fermat_27_six.py)
with PARI/GP installed.

    python3 -B 04-computation/experiments/fermat_27_six.py

It constructs and verifies primality certificates, checks each
simple prime modulo its square, enumerates the indicated starting
points and windows, and prints \(c_p,x,S\) at every partial index.
Masks count the first point as bit zero. For each partial table
it checks every possible binary correction orthogonal to \(x\).
No missing factors are assumed prime. This calculation leaves
\(F_{20},F_{24}\) outside the sample and supplies no all-width
nonvanishing assertion.

<details>
<summary>Exact output and SHA-256 checksums</summary>

```text
certified factors 20
seed 27, unique window (319, 479, 719, 1079, 1619, 2429)
12 axis coefficients [3, 1, 6, 1, 1, 2] twist mask 55 S rows [45, 57, 24, 1, 60, 35]
13 axis coefficients [1, 2, 2, 1] twist mask 11 S rows [40, 59, 51, 34]
14 axis coefficients [1] twist mask 0 S rows [23]
15 axis coefficients [1, 4, 2] twist mask 1 S rows [26, 5, 49]
16 axis coefficients [1, 1] twist mask 0 S rows [30, 27]
17 axis coefficients [1, 1] twist mask 32 S rows [11, 41]
18 axis coefficients [2, 1] twist mask 2 S rows [46, 35]
19 axis coefficients [2, 2, 1] twist mask 17 S rows [54, 46, 33]
21 axis coefficients [1] twist mask 32 S rows [32]
22 axis coefficients [2] twist mask 1 S rows [19]
23 axis coefficients [1] twist mask 1 S rows [49]
25 axis coefficients [2, 1, 5] twist mask 6 S rows [2, 60, 38]
26 axis coefficients [2] twist mask 1 S rows [41]
27 axis coefficients [2, 1] twist mask 0 S rows [48, 38]
28 axis coefficients [2] twist mask 1 S rows [57]
29 axis coefficients [2] twist mask 2 S rows [62]
30 axis coefficients [10, 1] twist mask 16 S rows [19, 48]
31 axis coefficients [2] twist mask 0 S rows [30]
32 axis coefficients [2] twist mask 0 S rows [4]

138a340f60e3d291644a3e8f187ab67dc7e7d55daa7d60c0029ff8a17c54ea64 fermat_27_six.py
1be50037d9c5a8814fa7fd43e56dd9ca0f9c72eb0fbf2a416b412c8f18f87341 stdout
```

</details>
