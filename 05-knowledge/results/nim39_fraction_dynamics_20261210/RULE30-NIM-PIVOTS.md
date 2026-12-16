# Extending the 17 by 17 collision matrix

**FINITE-EXACT.** The [original matrix](RULE30-NIM-TABLE.md) is a submatrix of a nonsingular **20 by 20** matrix from the actual Rule 30 seed. There is a nonsingular **21 by 21** matrix with the same interpretation when we include a short verified agreement just past the cone. One binary projection removes the exterior terms simultaneously on **25** independent columns. Varying time shifts instead of exponents gives two nonsingular **2,097,152 by 2,097,152** Hankel matrices at one scale. The scale of that last number reflects the much larger number of available time shifts. All these are finite observations. [Unbounded rank](RULE30-NIM-SEAMS.md) is the target for Problem 1.

## Different powers of two

Write $a_t(x)$ for the single-seed cell, $c_t=a_t(0)$, and let $C_i(t)$ denote the nonlinear collision term at zero over $h=2^i$ ticks. By [the dyadic identity](Rule30NimCurrent.lean),
$$
 B_i(t)=c_t\oplus c_{t+h}=C_i(t)\oplus E_i(t),\qquad
 E_i(t)=a_t(-h)\oplus a_t(h).
$$
The following are the $B_i$ columns in increasing order $0\le i\le24$. Bit $t$ reads date $t$, with bit zero least significant. Each column is a 32-bit word.

~~~
4f2d72a6 e8bbcbf5 92953908 dbbc6a98 f367d6f2
a0602595 3df32c34 7b7146e4 a8f27860 714af769
9495bf3a 2e30e2f9 f33d011a 851d01ee 9eb721f7
7d9b4cb6 ecc0dab4 68d2c6a5 818956ae c42e7e35
ab2a294b ca4e75cc 07bc65a7 e7a285c0 849e9ae9
~~~

* On exponents 5 through 24 and dates 0 through 19, $B=C$ by support. All 20 rows are independent.
* At exponent 4 the two exterior bits agree through date 22. On exponents 4 through 24, dates 0 through 19 and **21** give rank 21 with $B=C$. Date 20 is dependent on those first 20. This is a real failure of extension by the very next date.
* The 25 columns of $B$ alone have rank 25 on dates 0 through 23 and 26. To keep only the nonlinear terms, stack the five nontrivial columns of $E$ beside all 25 columns of $C$. These 30 columns are independent on dates 0 through 28 and 30. In particular, after quotienting by the five exterior vectors, the 25 collision columns are still independent. This is a projection across dates. The individual entries of $C$ and $B$ can differ there.

The last operation has an all-width interpretation. On any finite time window and exponent set let $q$ be the rank of $[E\ C]$ minus the rank of $E$. Block column addition gives $[E\ C]$ and $[E\ B]$ the same image, so $q\le\operatorname{rank}B$. Thus unbounded $q$ would suffice for nonperiodicity. On the first $n$ dates at most $\lceil\log_2 n\rceil$ exterior columns can be nonzero. This allows including small exponents in a large computation without treating their exterior terms as random errors.

For the first 32 dates the binary codes spanned by the **current** columns have the following minimum weights and numbers of nonzero words attaining them. We used every nonzero mask, in Gray code order.

| Exponents | Minimum weight | Multiplicity |
|---|---:|---:|
| 5 through 24 | 4 | 9 |
| 4 through 24 | 4 | 16 |
| 0 through 24 | 2 | 2 |

In particular the first two codes survive any three date erasures. Each admits a fatal four-date erasure.

Across the 241 nonempty intervals of exponents $[i,j)\subseteq[0,25)$ with $j-i\le2^i$, use dates $0\le t<\min(32,2^i)$. Six fail full rank in this range, namely $[0,1),[1,3),[2,4),[2,5),[2,6),[3,11)$. The remaining 235 need the following numbers of extra dates beyond a square to reach full rank.

| Extra dates | 0 | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Intervals | 77 | 84 | 47 | 17 | 6 | 3 | 1 |

## Shifts of a single power

For $1\le i\le23$ put $m=2^{i-1}$. Use $m$ rows and $m$ columns numbered from zero. At both offsets $e=0,1$ all entries $C_i(e+s+t)$ are in the collision-only triangle. Compare [the earlier continued fraction study](../rule30_continued_fraction_2adic_20261113/README.md) of the center itself.

| $i$ | Size | Rank at 0 | Rank at 1 |
|---:|---:|---:|---:|
| 17 | 65,536 | 65,533 | 65,533 |
| 18 | 131,072 | 131,071 | 131,072 |
| 19 | 262,144 | 262,142 | 262,143 |
| 20 | 524,288 | 524,288 | 524,288 |
| 21 | 1,048,576 | 1,048,574 | 1,048,575 |
| 22 | 2,097,152 | 2,097,152 | 2,097,152 |
| 23 | 4,194,304 | 4,194,303 | 4,194,303 |

**Why the degree calculation gives exact rank.** For $n\ge m\ge1$ put $L=n+m-1$ and let $P$ have the $L$ successive bits as its coefficients, earliest first. A kernel vector of the $n$ by $m$ Hankel matrix in reverse order gives a polynomial $V$ of degree $<m$ with $PV=W\bmod X^L$ and $\deg W<m-1$. Indeed the $n$ row products are exactly coefficients $m-1,\ldots,L-1$ of $PV$.

The pairs $(A,R)$ with $PA=R\bmod X^L$ have polynomial basis $(0,X^L),(1,P)$. Run Euclid on the second components, applying the same operations to the first. Every consecutive pair is a basis because the division and swap are invertible over the polynomial ring. Stop when the remainder degrees are $D\ge m-1$ and $d<m-1$, allowing the zero remainder. The second basis vector has $\deg A=L-D$. This holds at initialization, and multiplying by the next quotient increases that degree by the drop between the two preceding remainder degrees, strictly outgrowing the other term.

For a kernel pair $(V,W)$ the determinant $VR-AW$ is divisible by $X^L$. Both products have degree $<L$ by the displayed bounds. Hence the determinant vanishes. Since our pair of Euclidean vectors is a basis, $(V,W)$ must be a polynomial multiple of $(A,R)$. The two degree cutoffs therefore give nullity
$$
      \max(0,\min(m-(L-D),m-1-d)).
$$
For zero remainder ignore the second cutoff, equivalently use $d=-1$ in the formula. Hitting degree $m-1$ guarantees full rank immediately. At $i=22$ both offsets hit degree $2,097,151$. At $i=23$ both miss full rank by one, with $(D,d)$ equal to $(4,194,307,4,194,302)$ and $(4,194,306,4,194,302)$ respectively. The [C++ implementation](rule30_nim_hankel.cpp) checks its formula against ordinary elimination on all 425,986 possible rectangular cases of bit length 1 through 14.

## New four-read counts

At width 24 the $2^{24}$ dates from zero have 8,393,734 ones. The [Nim rectangle test](RULE30-NIM-HESSIAN.md) uses all unordered pairs of different positions within each group, and every origin.

| Digit groups | Negative | Total | Signed excess |
|---|---:|---:|---:|
| Odd and even positions | 36,540,527,968 | 73,081,552,896 | 496,960 |
| Lowest and highest eight | 6,576,558,328 | 13,153,337,344 | 220,688 |

The signed biases are $0.0000068000744$ and $0.0000167780993$. The first is below the width-23 value. The conditional mean estimate in [the stopping argument](RULE30-NIM-GATE.md) remains open at growing widths.

### Choosing one residue class of positions

Use the four positions $4,4+d,4+2d,4+3d$, the first two for rows and the last two for columns. The signed excess has denominator $2^{24}$ for the mean. The last column counts negative signs among the $2^{23}$ base tapes with equal row digits in the [four-corner convention](RULE30-NIM-FIRST.md), so that the physical row comparison swaps a one and a zero.

| Spacing $d$ | Signed excess | Negative with row swap |
|---:|---:|---:|
| 1 | 12,144 | 4,190,276 |
| 2 | 9,328 | 4,191,912 |
| 3 | −2,352 | 4,196,312 |
| 4 | −14,112 | 4,200,944 |
| 5 | −3,920 | 4,195,864 |
| 6 | −3,024 | 4,197,776 |

This keeps the positions fixed at each spacing. The [two-clock criterion](RULE30-NIM-CLOCKS.md) instead allows a search for one sign, with only the row gap specified.

## Reproduction

Run from the repository root. The [pivot and four-read checker](rule30_nim_pivots.py) requires Python 3.10+ and NumPy. It checks the generated byte file's SHA-256 and the digest of the older $2^{23}$-byte prefix. The square ranks use no floating point. The digest of the full $2^{24}+32$ bytes is a442930e1399646559714be93c0bd6d803cbce84c5b712157aa2bb7235130837.

~~~sh
d=$(mktemp -d)
p=05-knowledge/results/nim39_fraction_dynamics_20261210
c++ -O3 -march=native -std=c++17 04-computation/experiments/eight_rule30.cpp -o "$d/center"
"$d/center" 16777248 "$d/bits"
python3 -B "$p/rule30_nim_pivots.py" "$d/bits"
c++ -O3 -march=native -std=c++17 "$p/rule30_nim_hankel.cpp" -o "$d/hankel"
"$d/hankel" "$d/bits" 23
~~~
