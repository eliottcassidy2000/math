# Two staircase recursions, two Fourier sheets, and literal rational phases

Start with the [old folded recursion](../collatz27_field_ring_folded_tournament_recursions_20261205/README.md), the [two-staircase binary matrix](TWO-STAIRCASES-LINE-ALGEBRA.md), and the [one-eighth multiplication wedge](ODD-TABLE-FLOWS-AND-SIGNED-LIFTS.md). The three constructions share coordinates but not all operations.

## 1. The same reflection has two sheets

Write N=n−3. The full staircase consists of x+y+c=N with all coordinates nonnegative. The three faces x>0,y>0,c>0 have the equal unit cost that gives A+B+C−D−E−F+G. The reflection x↔y folds them into a=min(x,y), b=|x−y|, c, of weights 2,1,1. Now A,B are the b,c faces; C is their overlap; D is the a face; E,F,G are its overlaps. Hence A+B−C+D−E−F+G. The apparent sign disagreement comes from a different assignment of the letters to faces and intersections, not an arithmetic contradiction.

For functions on the full board, the symmetric sheet is a function on b≥0; the antisymmetric sheet vanishes at b=0 and is a function on b≥1. Lowering b by one on the latter identifies its *coordinates* with the folded board of size N−1. The two generating functions are 1/[(1−z)^2(1−z²)] and z/[(1−z)^2(1−z²)]; their sum is 1/(1−z)^3. In characteristic unequal to two the sheets are the literal projections (I±R)/2. In characteristic two they cannot split: on each exchanged pair, (I+R)^2=0 and the image equals the fixed line; globally ker(I+R)/im(I+R) consists exactly of the fixed-axis coordinates. This is one reason to lift a binary board before asking for signed harmonics.

Give b a phase q^b, and write q=u+iv, q⁻¹=u−iv, u²+v²=1. The folded *complex* address series is
```
L(z,q) = 1 / [(1-z^2)(1-z)(1-qz)].
```
Shifting the b,c,a cuts contributes qz,z,z² respectively. Expanding 1−(1−qz)(1−z)(1−z²) gives the seven signed folded terms with their weights. This exactly covers every non-origin slot, no counting approximation. Using the [trig addition identities](https://dlmf.nist.gov/4.21), its even and odd phase readings are the literal fractions
```
C(z) = (1-u z) / [(1-z^2)(1-z)(1-2u z+z^2)]
S(z) = v z     / [(1-z^2)(1-z)(1-2u z+z^2)].
```
Pairing the full-board mirror lifts gives 2C−1/[(1−z²)(1−z)] for the full cosine reading and zero for the sum of signed sine readings. The sine fraction above reads the *positive* shore of the odd sheet. The former simplifies to 1/[(1−z)(1−2u z+z²)], exactly the full board with the x and y shifts weighted q and q⁻¹. At q=1 this recovers the original unweighted laws. Note that counting the odd basis dimension is not evaluating the odd sine reading at q=1 (which vanishes).

## 2. Binary transition matrices act on the two sheets

For odd m, on indices x modulo m, use the binary one-hot matrix M_a e_x=e_(ax). Multiplication composes these matrices; transposed action on functions takes the Fourier mode k to ak, since exp(2πik(ax)/m)=exp(2πi(ak)x/m). It commutes with negation of x, and hence acts separately on cosine and sine. Write g=gcd(a,m), d=m/g. The two ranks over characteristic zero are exactly (d+1)/2 and (d−1)/2. Indeed restriction to the image subgroup is onto its even and odd functions (extend by zero), and pullback from the image subgroup is injective. The difference of one is the fixed zero. For a=3 these ranks are 10 and 9 mod 19, but 5 and 4 mod 27. This is another way to see why matching the two order-18 **unit** clocks does not match the full arithmetic.

The entire modular phase table has entries exp(2πiab/m), so its positive triangular wedge determines both real sheets: transpose preserves both; input negation preserves the cosine and negates the sine. With full matrices C_m,S_m and negation permutation R, the Fourier-matrix identity gives C_m²=m(I+R)/2, S_m²=m(I−R)/2, and C_m S_m=0. These are distinct from multiplying two arbitrary binary matrices. The 1/2 denotes an actual projector over characteristic zero, not binary division.

## 3. Fractions with literally rational legs

For rational tilt t=A/B use q=((B²−A²)+2ABi)/(A²+B²). This gives actual rational coefficients in section 1, not approximations to cyclotomic phases. Angle composition is the Gaussian product: pairs (A,B),(C,D) compose to (AD+BC, BD−AC) before normalization. A finite Fourier clock is not a nontrivial odd-order rational rotation: if q is torsion then 2u=q+q⁻¹ is a rational algebraic integer, and rational u,v on the circle then give only ±1,±i. Keep “a residue class in a true m-periodic phase table” distinct from “a sample of an infinite rational phase.”

For q=(4+3i)/5, the literal cosine and sine have legs 4/5 and 3/5. The sampled matrix V=(q^(ij)) for i,j=0,...,m−1 is an invertible Vandermonde over Q(i) for every m, because q is nontorsion. Translating the finite indexing window amounts to invertible row/column scalings and a scalar. It does **not** turn V into a table on residues over Q. The same rational sample can be interpreted modulo integers coprime to 5. At 19, q=(16,12) has order 20 in the Gaussian residue field, so the 19×19 rational sample has unit determinant mod 19. At 27, q=(17,6) has order 18, not 27; most of its linear information disappears, even though there are 18 distinct phase values.

## 4. Exact local loss at the 27 board

The Gaussian 3-adic integer ring is unramified, with uniformizer 3 (X²+1 is irreducible mod 3). Here q≡−1 mod 3 and v_3(q²−1)=1 because q²−1=(-18+24i)/25. Consequently v_3(q^k−1)=0 for odd k, and 1+v_3(k/2) for even k>0. For the second assertion, raising 1+3^r u with unit u to a power prime to 3 preserves r; cubing raises r by one, by direct binomial expansion.

Change the column monomials of V to the monic Newton polynomials P_j(X)=product_(0≤i<j)(X−q^i). This is an invertible integral column change, and gives a lower triangular evaluation matrix. Its diagonal at j has valuation r+v_3(r!), where r=floor(j/2), because the differences are indexed by 1,...,j. Every entry below it in the same column has at least that valuation: in any interval of j consecutive difference indices there are at least r even indices, whose halved indices include r consecutive numbers and therefore give a product divisible by r!. Divide each column by its diagonal over the local ring to leave a lower unitriangular matrix. Thus, up to units, the Smith factors are exactly 3^(r+v_3(r!)) in increasing j. In a square board of order m use the first m factors.

In particular the 27×27 rational phase sample, reduced mod 27 over the Gaussian extension, is equivalent to diagonal **1,1,3,3,9,9, then 21 zeros**. At the three successive mod-3 layers the live directions are 2,4,6. This is different from both the 18 distinct powers mod 27 and the 5/4 sheet ranks of the binary map multiplying by 3. The distinction is useful: distinct output labels, the rank of a one-hot chart, and recoverability of rational phase mixtures are three different invariants.
