# Recovering child counts from a five-parent quadric

**PROVED.** Let $p\ge7$ be prime. Suppose $p+1$ unit speeds at the square clock cover the primitive numerators at threshold $1/(2p)$ and occupy exactly five signed parents. After a common unit dilation, write the parents as $(1,a_2,a_3,a_4,a_5)$, with positive signed representatives. The projective quadratic part of their second-moment equation determines all five child multiplicities uniquely.

For parent $a_i$, the digit observed at $y$ from one child has the form $b+x_i(y)$, where $b$ is constant and
$$
     x_i(y)=-\frac{\operatorname{round}(a_i y/p)}{a_i y}\in\mathbb F_p,
     \qquad 1\le y\le (p-1)/2.
$$
Here $x_1=0$. At each observation the multiset of $p+1$ digits is the entire field with one duplicated digit. Its sum equals that digit and its second power sum equals the square of that digit. Therefore the [carry moment equation](SQUARE-MOMENTS.md) on the four moving coordinates has a quadratic part $q$ proportional to
$$
       q_{ii}=d_i(1-d_i),\qquad q_{ij}=-2d_i d_j\quad (i<j),
$$
where $d_i$ is the number of children in moving parent $i$, and $q_{ij}$ is the coefficient of the single monomial $x_ix_j$. Each $d_i$ lies in $1,\ldots,p-1$, hence all six off-diagonal coefficients are nonzero. Extend their notation by $q_{ji}=q_{ij}$. For three distinct moving indices $i,j,k$,
$$
       \frac{q_{ik}}{q_{jk}}-\frac{2q_{ii}}{q_{ij}}
       =\frac{d_i}{d_j}+\frac{1-d_i}{d_j}=d_j^{-1}.
$$
Both ratios survive a common scaling. Thus any choice of auxiliary $i,k$ recovers the same four multiplicities for a realizable form. Their representatives in $1,\ldots,p-1$ determine the first multiplicity by subtracting their sum from $p+1$.

The recovery formula works for any number of parents at least four, since it requires only three moving indices. For any support size the true leading matrix is $\operatorname{diag}(d)-dd^{\mathsf T}$ with $d$ the vector of moving counts. Its determinant is $(1-\sum_i d_i)\prod_i d_i$ by the matrix determinant lemma. The first factor equals the omitted parent's count in the field. Thus a genuine leading form is nonsingular, including when some parents have one child.

Five parents allow a shorter obstruction. For four distinct moving indices $i,j,k,\ell$, the three field elements
$$
      q_{ij}q_{k\ell},\qquad q_{ik}q_{j\ell},\qquad q_{i\ell}q_{jk}
$$
must be equal and nonzero. Each is $4d_id_jd_kd_\ell$ times the square of the common scaling. Failure of either condition can be detected before any multiplicities are recovered.

To obtain all possibilities from the parent shifts, row-reduce the evaluation matrix over $\mathbb F_p$ with columns ordered as the constant, the four linear monomials, then the ten quadratic monomials. Rows whose pivots lie in the quadratic block give all constraints on the leading form after the five affine coefficients have been eliminated. Enumerate each projective solution by setting its first nonzero free coefficient to one. For each solution with six nonzero cross coefficients, recover the four counts, check that all ten coefficients agree with their prescribed values up to scale, and require a positive first count. Failure of these necessary conditions rules out the entire parent assignment.

The [exact count replay](five_count_replay.py) accepts one line `survivor p a b c d` for each first-stage tuple $(1,a,b,c,d)$. Its positive control evaluates a translated quadric over $\mathbb F_{11}$ and recovers the counts $(2,3,2,2,3)$.

## Five-parent exclusion

**FINITE-EXACT.** The [support census](FIVE-SUPPORT.md) over the 46 primes from 73 through 317 starts from 57,384,262 five-parent dilation orbits and passes 60 to the child-count test. The following primes account for every survivor. The other 40 primes pass none.

| Prime | Parent tuples | Projective leading forms | Forms with six nonzero cross coefficients | Forms with equal nonzero products |
|---:|---:|---:|---:|---:|
| 73 | 34 | 107 | 0 | 0 |
| 79 | 15 | 15 | 1 | 0 |
| 83 | 7 | 7 | 0 | 0 |
| 89 | 2 | 2 | 0 | 0 |
| 101 | 1 | 1 | 0 | 0 |
| 103 | 1 | 1 | 0 | 0 |
| **Total** | **60** | **133** | **1** | **0** |

The one full-cross form occurs at $p=79$ on parents $(1,9,12,15,21)$. In lexicographic order of moving pairs its six coefficients are $(58,56,31,22,15,1)$. The products pairing disjoint edges are $58,50,50$ in $\mathbb F_{79}$, so no choice of actual child counts produces this form.

**PROVED with finite-exact cases.** For every prime $p\ge7$, a primitive square-clock cover with $p+1$ unit speeds and without a full signed parent cannot have exactly five parents. The [all-support search](SQUARE.md) handles primes through 71. At larger primes the [five-parent height and Fourier bounds](FIVE-GRAM.md) require at least four heavy parents and $p\le317$. The complete parent census and the products above exclude every remaining case.

Write the full output of the [support replay](five_support_replay.cpp) to a file as described in [the first-stage proof](FIVE-SUPPORT.md). Run `python3 -B five_count_replay.py --whole FIRST_STAGE_OUTPUT` in this directory. This mode checks that all 46 prime summaries are present, that their orbit counts agree with the cyclic five-subset count, and that the number of distinct tuples at each prime matches its declared survivor count.
