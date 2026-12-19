# The floor boundary is a unimodular divisor board

The [archived all-modulus floor reciprocity](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/arithmetic_braids2_20260917_floor_reciprocity.md) already proves the three scalar formulas and their exact domains. This note retains the **whole** fold instead of its total, and connects it to the [F=U+S divisor profiles](https://github.com/eliottcassidy2000/math/commit/99181f1707aff5f8323e21f1cfa86527a3413af1).

For n≥2 and 1≤i,j<n, set K_(ij)=1[n divides ij], **including diagonal entries**. The unfused floor rows read it exactly:
```
K_(ij) = floor(ij/n)+floor((n−i)j/n)−(j−1).
```
Therefore twice the scalar multiplication-floor defect is the total mass of this board. By contrast the cubic floor defect is twice smaller than the number of nonzero i with i³=0 modulo n; that same boundary appears in the inverse cube-root sum. The retained matrices see more than either total.

## Integral row directions are exactly the proper divisor slots

Every row with gcd(i,n)=d has its ones precisely at j divisible by n/d. Thus the row supports are ordered by inclusion exactly as the divisor d is ordered by divisibility. All unit rows vanish. Collapse repeated rows and columns by subtracting representatives, then discard the zero rows and columns. The remaining square block has one index for each proper nontrivial divisor. Complement a column index f to g=n/f. The block now has entries
```
K_(d,n/g) = 1[g divides d].
```
This is the divisor-poset zeta matrix, unit lower triangular in any linear extension. Consequently the original board has exactly F unit Smith factors and no others except zero. In particular its rank is F over every field, including characteristic 2. The inverse after reindexing is the divisor Möbius matrix (entry μ(d/g) for g|d). Comparisons of *full folded rows*, not the scalar zero-pair count, can therefore isolate each proper divisor coordinate with integral coefficients.

After discarding the isolated unit rows, this is the loop-retaining zero-divisor matrix studied by [Matthew Young, whose Theorem 2.6 already gives the compressed determinant and rank](https://msp.org/involve/2015/8-5/involve-v8-n5-p05-p.pdf). Retaining the diagonal is essential: it records actual self-annihilation.

The real signature has a second exact read. Before complementing columns let P be the permutation d↦n/d on the compressed axes. The symmetric path P+t(K_compressed−P), 0≤t≤1, is nonsingular throughout: after complementing columns it is unit lower triangular. At t=0, complement pairs contribute one positive and one negative eigenvalue, while a fixed divisor contributes one positive. Repeating coordinate rows and columns adds only zero eigenvalues (or, equivalently, factor through the class-indicator matrix with full column rank). Thus the rank is F and the difference between the positive and negative counts is exactly 1[n is a square].

### Complement pairs give an integral block decomposition

The real signature can be refined without square roots or diagonal rescaling. Work in the proper-divisor block; the full board is integrally congruent to it plus zero rows and columns, by doing matching row and column differences in each repeated gcd class.

Among the remaining labels choose a minimal divisor d, and let f=n/d. Since the remaining set is complement-closed, the d-row is zero except for its entry at f. If d=f this is an isolated [1] block. Otherwise its block with f is [[0,1],[1,b]] with b=1[n divides f²]. Each remaining row pairs only with f and not d in that block, so subtracting the needed integer multiple of d removes its pairing with the block without altering *any* other remaining entry. Continue on the remaining complement-closed set. The block is hyperbolic when b=0, and integrally diagonal (1,−1) when b=1, using f and d−f.

An unordered distinct complement pair contributes the diagonal block exactly when its two divisors are comparable: then the smaller d necessarily appears first, and f² is a multiple of n iff d divides f. Put ε=1[n is a square]. The count of such pairs is therefore A=∏_(p^e||n)(floor(e/2)+1)−1−ε (the omitted smaller divisor 1 and the omitted self-pair √n). The explicit marked decomposition has A odd blocks (1,−1), (F−ε)/2−A hyperbolic blocks, and ε single [1] blocks. In the three balance shapes p,p³,p²qr, this gives respectively no blocks; one odd block; and one odd block plus four hyperbolic blocks. The weights on repeated residues still differ, but they introduce only null directions in this integral form.

## F, U, S and the cube-zero cut inside the same board

In the support poset, minimal nonempty rows are precisely the proper prime atoms. Joins of subsets of those atoms give squarefree gcd labels, provided the join is still proper; the empty join is omitted. Thus:
- the atom-row span has rank U;
- the squarefree-row span has rank S;
- the quotient of the full span by the squarefree span has dimension F−S.

So the balance equation is exactly equality between the number of atom directions and the dimension left over after the squarefree rows. In the balanced cases this is more than a numerical echo:
- for p both sides are empty;
- for p³, match atom p to the nonsquarefree direction p², which pairs against the column p with value 1;
- for p²qr, match atoms p,q,r to the nonsquarefree directions p²,p²q,p²r. Against the ordered complementary columns qr,r,q these three directions give the fixed unimodular block
```
1 0 0
1 1 0
1 0 1.
```
At n=60 its row labels are 4,12,20 and its column labels 15,5,3. This is the same bottom-and-two-atoms shape from the archived divisor balance proof, now represented by actual carry comparisons.

The cubic and inverse-root scalars count the *weighted* cube-zero rows. There is a second, unweighted rank invariant: restricting K to rows with i³=0 gives rank
```
∏_(p^e||n) (e−ceil(e/3)+1) − 1 .
```
Indeed the available gcd labels have valuation at least ceil(e/3) in each prime slot. The full proper rows remain independent, and the minus one removes the missing zero residue (gcd n). Across p,p³,p²qr the respective ranks are 0,2,1, while their nonzero cube-zero **masses** are 0,p²−1,p−1. To recover the scalar mass from the compressed chart, weight each row d by φ(n/d). Thus the three user equations, the divisor balance, and the 3+1 boundary share the same carrier only when one keeps track of whether one is reading a direction, a weight, or a complementary column.

This is a finite arithmetic and linear-algebra dictionary. It does not give a primality algorithm or a conjectural descent proof.
