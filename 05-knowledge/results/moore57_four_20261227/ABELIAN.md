# Four-branch interpolation for abelian translations

**PROVED conditional on a degree-57 Moore graph, using a FINITE-EXACT exclusion.** Choose any root and four of its branches. If their six internal matchings can be written as translations of one abelian group of order 56, every prescription of residues on the 224 selected leaves extends to a global $-8$ eigenfunction modulo 71. The number of extensions is $71^{1296}$. This includes **every connected four-branch cover with abelian closed transport group**. No assumption is made on the other 53 branches, and there is no requirement of a graph automorphism.

Indeed in the connected case the closed group acts transitively on a fiber. A point stabilizer in a transitive abelian permutation group acts trivially everywhere, so this action is regular. Identifying the fibers via one base branch then writes all matchings as translations. The translation theorem also allows disconnected covers when the labels form one group of order 56. It leaves arbitrary noncommuting transports and more general disconnected actions unresolved.

## Three tests on arbitrary matchings

Write $D$ for the cubic adjacency on the four selected branches and $N$ for the $2968\times224$ incidence from the other leaves to these four. A row of $N$ has four neighbors, one in each selected branch. By the [restriction argument](../moore57_nonlinear_20261227/SEVENTY-ONE.md#three-entire-branches), an obstruction is exactly a nonzero $f$ over $\mathbb F_{71}$ with $Df=7f$, zero sum on each branch and $Nf=0$. The branch sums are in fact automatic, since their vector satisfies the same eigenvalue equation for $K_4$, with spectrum $3,-1$. Once obstructions are excluded the count is $71^{1520-224}$.

**Quadratic test.** Write $z$ for any integral lift of $f$. The direct and two-step route identity gives
$$
 N^tN=56I-D-D^2+(J_4-I_4)\otimes J_{56}.
$$
The last term contributes a multiple of $71^2$ to the quadratic form at $z$ by the branch sums. Since $Nz$ and $(D-7I)z$ are divisible by 71, expansion about 7 gives the necessary condition
$$
 q(f)=z^t(D-7I)z/71=0\pmod {71}.
$$
Here $56I-D-D^2=-15(D-7I)-(D-7I)^2$ and 15 is a unit. The expression is well defined on the kernel, independently of the lift.

**Integer pair histograms.** For two different selected branches $i,j$ take all $56^2$ ordered slot pairs, deleting the matching and the two routes through the other selected branches. Denote the histogram of $f(u)+f(v)$ over the remaining 2,968 pairs by $H_{ij}$, indexed by residues. Each remaining pair occurs in exactly one exterior row, since all 56 routes partition the target slots at every source. For each pairing $ij\mid kl$ of the four branches one therefore needs
$$
 H_{ij}(s)=H_{kl}(-s)\qquad(s\in\mathbb F_{71}) .             \tag{1}
$$
The counts in (1) are ordinary integers. For any given pairing at least $\tfrac12\sum_s|H_{ij}(s)-H_{kl}(-s)|$ exterior equations must fail, since each failed row contributes at most two to this sum.

**Cubic identities.** In the field let $M_3=\sum_x f(x)^3$ over the selected leaves. For branch pair $ij$ write $S_{ij}=\sum ab(a+b)$ over its direct matching with endpoint values $a,b$. For each leaf $x$ on either of the two other branches, let $a,b$ be its neighbor values on $i,j$, and put $T_{ij}=\sum_x f(x)ab$ over these leaves. Then every pairing must satisfy
$$
 7(S_{ij}+S_{kl})+8(T_{ij}+T_{kl})=25M_3 .                 \tag{2}
$$

To see this, the third moments of the two full pair lists add to $56M_3$ by zero branch sums. Those of the retained lists add to zero by (1). Compute the omitted contributions using the 224 internal stars. Each star consists of its center $x$ and the three neighbors there, with values $a,b,c,d$ in branch order. Its projection to a specified pair gives each direct pair twice across all stars, and each two-step pair once. Thus subtract the direct pairs once. Put $s=a+b+c+d=8f(x)$. The identity
$$
 (a+b)^3+(c+d)^3=s^3-3s\left(\sum_{r<t}a_ra_t-ab-cd\right)
$$
uses $(a_1,a_2,a_3,a_4)=(a,b,c,d)$. Comparing pairings, the only variable term after division by three is $\sum_x s(ab+cd)-S_{ij}-S_{kl}$, the left side of (2). Summing this over all three pairings gives $8\cdot28M_3-7M_3$. Indeed $\sum_{ij}S_{ij}=7M_3$ over the six branch pairs by the eigenvalue equation. Also
$$
 \sum_x f(x)\sum_{r<t} a_ra_t
 =7M_3+\tfrac12(49M_3-7M_3)=28M_3
$$
by self-adjointness, moving $D$ from the pointwise square $f^2$ to $f$. Division by three gives $217/3=25$ in the field. These are constraints on the actual six matchings even without a translation model.

## Reducing the abelian cases

Label the branches $0,1,2,3$ and normalize the three matchings from 0 to be identity. Write $X,Y,Z$ for the shifts from 1 to 2, 1 to 3 and 2 to 3. The subgroup $L$ they generate has order $m\mid56$. Each coset gives a component of $m$ sheets. Let $\omega=4+4i$ with $i^2=-1$ in $\mathbb F_{71^2}$. It has order 56. Evaluating every character of $L$ at $X,Y,Z$ gives exponents $(x,y,z)$ of $\omega$, forming a subgroup $S\subseteq(\mathbb Z/56)^3$ isomorphic to the character group. The characters separate points and give a basis of functions on $L$: decompose into cyclic factors and use the geometric sums, valid since 71 is prime to $m$.

The four triangle gains and three quadrilateral gains in a character are
$$
 x,\ y,\ z,\ x+z-y,\ x+z,\ y-z,\ y-x .
$$
None of these seven forms may vanish on **all** of $S$, since a zero shift around the corresponding cycle would violate girth five. For a fixed character $(x,y,z)$ define $c(v)=\omega^v+\omega^{-v}$. The determinant of $7I-D$ on its four coordinates is
$$
 2110-7\{c(x)+c(y)+c(z)+c(x+z-y)\}
      -c(x+z)-c(y-z)-c(y-x).
$$
This is the permutation expansion, with constant $7^4-6\cdot7^2+3$ from fixed points and transpositions. A nonzero kernel requires a singular character.

The [phase enumeration](check_abelian.py) tests all $56^3$ triples. Exactly 156 are singular, with 12 of order 8, 96 of order 28 and 48 of order 56. These orders give a short exhaustive list of possible subgroups $S$ containing a singular triple $u$.

* Always test $\langle u\rangle$. At order 8 the only larger possibility adjoins a subgroup of order seven, so a generator can be taken to be $u+v$ with $7v=0$.
* At order 28 the only larger possibility has index two over $\langle u\rangle$. An element outside has double $ku$. If $k$ is even, adjust it by a multiple of $u$ to have order two. If $k$ is odd, adjust it to have double $u$, giving a cyclic generator. Both lists are enumerated.
* Order 56 needs no enlargement.

The subgroup determines the chart up to relabeling, by taking the dual group of $S$ and the three coordinate evaluations. Explicitly a cyclic generator triple $g$ of order $m$ gives shifts $g_j/(56/m)$ modulo $m$. For a generator $g$ of order 28 and an independent $h$ of order two, use $(g_j/2,h_j/28)$ modulo $(28,2)$. Branch permutations relabel by taking the directed triangle sums through the new branch 0. The program retains one representative per orbit under all 24 relabelings. The girth test leaves 366 subgroups of size 56 and 24 of size 28. They yield the following representatives. Kernel dimensions are checked independently by row reduction over $\mathbb F_{71}$.

| Sheets per component | Dimension per component | Representatives |
|---:|---:|---:|
| 56 | 2 | 10 |
| 56 | 4 | 11 |
| 56 | 6 | 2 |
| 28 | 4 | 2 |

## Excluding the kernels

The [kernel enumeration](abelian.cpp) takes a basis $B$ given by the free coordinates of $D-7I$ on one component. It forms $B^t(D-7I)B/71$ modulo 71 using integer representatives. Nonzero coefficient vectors are normalized to first nonzero coordinate 1. Among all common translations of their component, retain only the least renormalized vector in lexicographic order. This is legitimate because the quadratic test and the histograms use only internal data and all slot pairs. No translation of exterior vertices is presumed.

For a connected chart, the program solves the quadratic condition for the last coefficient, including linear and identically zero cases. It then tests (1). Counts are per representative.

| Dimension | Projective vectors passing the quadratic | Translation orbits | Passing (1) |
|---:|---:|---:|---:|
| 2 | 0 | 0 | 0 |
| 4 | 5,184 | 432 | 0 |
| 6, shifts $(8,16,53)$ | 25,769,664 | 920,376 | 0 |
| 6, shifts $(8,24,29)$ | 25,769,664 | 460,512 | 0 |

At $m=28$ retain all 363,024 projective vectors before testing the quadratic, giving 25,992 translation orbits on each component. The two components are identical. Use one nonzero representative on the first and either zero or a representative times a relative scalar $r$ on the second. Testing $r=1,\dots,35$ suffices since translation by 14 negates all four singular characters of order 28. The quadratic is $q(f_1)+r^2q(f_2)$, so only the indicated square roots are needed unless both vanish.

The program tests even moments of (1) before full histograms. For degree $d$, the full pair sum moment is
$$
 \sum_{a=0}^d\binom da M_i(a)M_j(d-a),\qquad
 M_i(a)=\sum_{x\text{ on }i}f(x)^a .
$$
Here $M_i(0)=56$ and odd moments vanish by the negating translation. The three omitted routes are subtracted separately on each component. Importantly, the product uses both components together, including pairs across them.

| Shifts mod 28 | After quadratic | After degree 4 | After degree 6 | After degrees 8, 10, 12 | Passing (1) |
|---|---:|---:|---:|---:|---:|
| $(1,3,13)$ | 333,189,072 | 362,072 | 181,512 | 181,512 | 0 |
| $(5,8,12)$ | 333,189,072 | 183,212 | 181,512 | 181,512 | 0 |

The counts here are tested combinations, with possible repetition up to component exchange. The full integer lists separate cases invisible to the low moments. This exhausts the abelian translation hypothesis.

Run `python3 -B check_abelian.py` in this directory using Python 3 and a C++17 compiler, with assertions enabled. [Recorded output](check_abelian.out). The computation uses integer arithmetic throughout. The program aborts on any surviving histogram. It enumerates local covers and candidate kernel vectors, without enumerating exterior completions.
