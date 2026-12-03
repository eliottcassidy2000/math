# How many simplex or Platonic summands are necessary?

Write \(\ell_d(N)\) for the fewest positive ordinary \(d\)-simplex numbers summing to \(N\), with \(\ell_d(0)=0\). Index the positive values by \(S_j=\binom{d+j}{j}\) for \(j\ge0\), so that \(S_0=1\). Repetition is allowed. Zero padding converts every assertion about at most \(h\) positive terms into one about exactly \(h\) nonnegative terms.

## The first failure of the dimension-plus-two budget

**PROVED.** For every \(d\ge4\), the first positive integer requiring more than \(d+2\) simplex numbers requires exactly \(d+3\). It is 29 for \(d=4\), 38 for \(d=5\), and \(4d+3\) for every \(d\ge6\).

For \(d\ge6\), put \(A=d+1\). The third coin \(S_2=(d+1)(d+2)/2\) exceeds \(4A-1\). Up to that point only 1 and \(A\) are available, giving \(\ell_d(qA+r)=q+r\) for \(0\le r<A\). The first three blocks peak at \(d,d+1,d+2\). In the fourth block the target \(4A-1\) first reaches \(d+3\). For \(d=4\), the coins through 29 are 1, 5 and 15. Reducing groups of five ones or three fives gives the minimum, first reaching seven at \(29=15+2\cdot5+4\cdot1\). For \(d=5\), the coins through 38 are 1, 6 and 21. Below 21 the maximum cost is seven. From 21 through 37 one can use a 21 and a remainder at most 16, whose minimum cost is at most six. For 38, using zero or one 21 gives eight terms either way.

For \(d=1\), one term always suffices. For \(d=2\), three triangular numbers suffice by Gauss and 5 requires three. For \(d=3\), the proposed five-term bound is Pollock's ordinary tetrahedral conjecture and remains **OPEN**. A four-term formula with negative indices is proved for a different domain. [Ponomarenko, ordinary and generalized tetrahedral numbers](https://vadim.sdsu.edu/maa-pollock-v3.pdf). For context on the higher-dimensional distinction between an order for every target and asymptotic representation counts, see [Dong, Nguyen and Zaharescu](https://link.springer.com/article/10.1007/s00025-025-02498-z).

## A dimension can force arbitrarily many summands per dimension

**PROVED.** Let \(m\ge1\) and suppose every integer from 1 through \(m\) divides \(d\). For \(0\le N<S_m\) the generating polynomial for the exact minimum cost is
\[
  \sum_{N=0}^{S_m-1}z^{\ell_d(N)}
    =\prod_{j=1}^m(1+z+\cdots+z^{d/j}).
\]
The unique maximum is \(M=dH_m\) at \(S_m-1\), where \(H_m=\sum_{j=1}^m1/j\). Every reflected pair of targets has complementary costs,
\[
 \ell_d(N)+\ell_d(S_m-1-N)=M.
\]

Indeed \(S_j/S_{j-1}=1+d/j=r_j\) is integral. Trading \(r_j\) copies of \(S_{j-1}\) for one \(S_j\) strictly reduces the number of terms. The reduced expansion has digits \(0\le a_j<r_j\) in place \(S_{j-1}\). Successive Euclidean divisions give its uniqueness, so every representation reduces to a shortest one with cost \(\sum_j a_j\). The box of digits runs through all \(S_m\) targets exactly once. Reflection complements each digit.

**PROVED, including the first incomplete block.** Without requiring \(m+1\mid d\), the exact maximum through the next simplex number is
\[
 \max_{0\le N<S_{m+1}}\ell_d(N)
       =dH_m+\left\lfloor\frac{d}{m+1}\right\rfloor.
\]
Its *first* occurrence is \(qS_m-1\), with \(q=\lfloor S_{m+1}/S_m\rfloor\). Below \(S_{m+1}\) reductions still give \(\ell_d(kS_m+t)=k+\ell_d(t)\) for \(0\le t<S_m\). There are \(q\) full blocks. The last full block attains \(M+q-1\) at its last entry. Any partial block after it omits the unique maximizing residue \(S_m-1\), so its cost is at most \(q+M-1\). For \(m=1\) this gives the exact maximum \(\lfloor3d/2\rfloor\) below \(S_2\) in every dimension.

| Dimension \(d\) | Integral steps \(m\) | Target \(S_m-1\) | Minimum terms |
|---:|---:|---:|---:|
| 6 | 3 | 83 | 11 |
| 12 | 4 | 1,819 | 25 |
| 60 | 6 | 90,858,767 | 147 |
| 420 | 7 | 488,761,105,565,009 | 1,089 |

Let \(g_d=\sup_N\ell_d(N)\). For each fixed \(K\), choose \(H_m>K\). Every dimension divisible by \(\mathrm{lcm}(1,\ldots,m)\) then has \(g_d>Kd\), giving a set of dimensions of positive lower density. On the subsequence \(d=m!\), \(H_m\sim\log m\) and \(\log\log(m!)\sim\log m\), so
\[
  \limsup_{d\to\infty}\frac{g_d}{d\log\log d}\ \ge1.
\]
The examples live below explicit simplex-number thresholds. The corresponding order for all sufficiently large targets in a fixed dimension is a separate question.

## Five Platonic solids on one set of indices

For each row with vertex count \(V\), the ordinary sequence has the form \(F(n)=n+(V-2)\binom n2+A\binom n3\). Let \(T(n)=\binom{n+2}{3}\) for \(n\ge0\) and put \(T(-1)=T(-2)=0\). The shift identity
\[
  F(n)=T(n)+(V-4)T(n-1)+(A-V+3)T(n-2)
\]
follows from the binomial recurrence for every \(n\ge0\). The shifted pieces and the elementary lower witnesses are as follows. The two open budgets have exact *individual* witnesses. The three settled rows have exact *universal* orders.

| Solid | \((V,A)\) | Multiplicities of the three shifts | Witness and minimum | Universal order |
|---|---|---|---|---|
| Tetrahedron | (4,1) | (1,0,0) | 17 costs 5 | 5 conjectured, OPEN |
| Octahedron | (6,4) | (1,2,1) | 17 costs 7 | 7 conjectured, OPEN |
| Cube | (8,6) | (1,4,1) | 23 costs 9 | 9, CITED |
| Icosahedron | (12,15) | (1,8,6) | 95 costs 15 | 15, CITED |
| Dodecahedron | (20,27) | (1,16,10) | 79 costs 22 | 22, CITED |

Brady proves the seven-term octahedral bound above \(\exp(10^7)\). The repository's subsequent paired-square constructions tighten the reduction. The cubic order nine has a machine-checked proof. [Brady](https://arxiv.org/abs/1509.04316), [paired-square constructions](../pollock_quaternion_rotation_cutoff_20261203/README.md), [Archive of Formal Proofs](https://isa-afp.org/entries/Wieferich_Kempner.html).

Basak, Dong, Saettone and Zaharescu prove the last two global orders and give eight-term bounds for every target at least \(10^{36}\) and \(10^{39}\), respectively. The only exceptions to the historical 13-term icosahedral bound are 47, 83, 94, 95 and 119. The unique exception to the historical 21-term dodecahedral bound is 79. [Theorems 1.5–1.8](https://arxiv.org/html/2608.08019v1#S1).

**PROVED, shared-index transfer.** For any fixed list of indices, sum each of the five sequences on those indices to obtain \((T,O,C,I,D)\). The coefficient rows give
\[
            I=8O-5T-2C,\qquad D=12O-9T-2C.
\]
These are all independent rational linear constraints on such vectors. Indeed the first three rows have determinant \(-2\), and evaluating the three shifted sequences at indices 1, 2 and 3 gives a triangular matrix with diagonal 1. Keeping a common index list therefore transports all five sums. Independently chosen decompositions can use different index lists and cease to satisfy this argument. The geometric source is the decomposition into simplex numbers from pointed triangulations. [Kim and Lee](https://arxiv.org/abs/1206.0511), [repository five-solid dictionary and four-index trade](../platonic_fermat_torsion_budgets_20261201/README.md).

## Reproduction

Run `python3 05-knowledge/results/integer_decomposition_geometry_20261203/budgets_check.py` from the repository root. The independent shortest-sum recurrence checks every target through the claimed first failure in dimensions 4 through 150, all costs up to the next coin for twelve listed integral-ratio cases, and the five small Platonic witnesses. It also compares all five polynomial evaluations through index 100. The formulas above supply the unrestricted proofs.
