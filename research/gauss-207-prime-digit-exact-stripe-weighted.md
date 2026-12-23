# 207 — Exact prime-digit agreement on the Boolean cube

2026-12-23. Source [207](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000207-mod-three-correlation-bound) gives the exact binary first-unavailable-digit theorem via multiplication rank and Wilson's inclusion-block ranks. Read intro, entire digit argument, waves interpolation and general-field parity mechanism. No Lean rerun. The following is a different target: a base-p digit with values in characteristic p, on Boolean inputs. It is an all-prime extension of the source's digit theorem, not a stronger mixed-characteristic correlation exponent.

## Theorem

Let p be prime, D=p^a (a≥0), K a field of characteristic p, x∈{0,1}^n and w=|x|. Define f(x)=floor(w/D) mod p in K. If n≥D, set m=floor((n−D)/2) and I={m+1,...,m+D}. Then the maximum exact agreement count of f with any K-valued polynomial of degree <D is

    A(n,p,D)= sum_{0≤w≤n, w mod pD ∈ I mod pD} C(n,w).

If n<D the target is zero and agreement is 2^n. Equality is attained by a polynomial in the lower base-p digits of w. This formula is valid over arbitrary extensions K of F_p.

### Proof

The Boolean function algebra has the monomial basis x^S. By Lucas, f=σ_D=∑_{|S|=D}x^S. For degree <D, multiplication by f−P has rank exactly the number of mistakes in the point-indicator basis. Its leading degree-D raising blocks are W_{j,j+D}, the subset-incidence matrices, independently of P. The sum of their ranks is a lower bound by a block-triangular minor.

Wilson's theorem, as stated in source 207 digit.tex, gives for 0≤j≤m

    rank W_{j,j+D} = ∑_{i=0}^j [C(n,i)−C(n,i−1)] 1[p∤C(j+D−i,j−i)].

Put t=j−i. By Lucas the indicator is 1 iff t mod pD < (p−1)D: adding D must not carry at digit a. On summing j the binomial differences telescope. The lower-half blocks therefore contribute

    ∑_{0≤t≤m, t mod pD <(p−1)D} C(n,m−t).

Complementing subsets transposes the block and replaces j by n−D−j. Thus the upper-half blocks contribute

    ∑_{0≤t≤n−m−D−1, t mod pD <(p−1)D} C(n,m+D+1+t).

Together these count exactly the weights outside I+pD·Z. This includes the middle-stripe endpoint convention for odd n−D; the two sides cannot double count.

For equality put e(w)=floor((w−m−1)/D) mod p. It vanishes precisely on I+pD·Z. The difference f(w)−e(w) is periodic with period D because both increase by one when w increases by D. Every function of w mod D is a polynomial of degree <D on Boolean inputs: its a digits are elementary symmetric σ_{p^i}, and univariate interpolation on each digit uses degree at most p−1, for a total Boolean degree at most ∑_{i<a}(p−1)p^i=D−1. Taking P=f−e proves equality.

## Weighted extension: ternary digits have a stronger symmetry

Let L=c_0+∑c_i x_i, integer c_i, and g=floor(L/D) mod p. Let r be the number of c_i nonzero modulo p. The optimal agreement fraction is at most A(r,p,D)/2^r (with the n<D convention). If all the nonzero c_i belong to one pair {c,−c} mod p, the bound is exact. In particular **every ternary weighted digit obeys the exact unweighted formula, regardless of integer weights**, after counting active coordinates.

Proof: add multiples of pD to coefficients to make them nonnegative. Lucas and the coefficient of z^D in (1+z)^L show g is of degree at most D, with degree-D coefficient on S equal to ∏_{i∈S}c_i mod p. Thus g differs by a lower-degree polynomial from its homogeneous leading part, which uses only active coordinates. The leading multiplication blocks of that part are obtained from ordinary incidence blocks by nonzero row/column scalings: the coefficient from S to T is ∏_{i∈T\S}c_i, the ratio of products on T and S. Condition on inactive coordinates and apply the rank bound above. If c_i=±c, complement the coordinates with negative residue. The new leading homogeneous part is c^D σ_D=cσ_D, so subtract a lower-degree polynomial to reduce exactly to the unweighted target. Restoring the inactive coordinates changes the predictor only by known lower-degree terms. This proves equality.

For p=2 or 3 every unit has this form. For p≥5 the upper bound need not be exact: take D=1, two active bits and weights 1,2. The four outputs 0,1,2,3 are distinct, so the best constant has one correct input, rather than the unweighted two. The first weighted split is therefore at prime 5, with two genuinely distinct sign classes of unit weights. This is a precise 3→5 statement, not a Fermat-prime theorem.

## Examples and connection to 204

At n=6,p=3,D=3 the three central weights 2,3,4 carry 50 of 64 positions. Neither a quadratic polynomial nor any extension-field quadratic can improve this; all integer weighted ternary digits on six active coordinates have the same sharp 50/64 agreement. At n=10,p=3,D=3 the accuracy is 672/1024. For p=3,D=9,n=27 the agreement is exactly ∑_{w=10}^{18}C(27,w)/2^27, computed by the same stripe rule. Prime 5 weighted two-bit counterexample shows why one cannot extend a symmetric optimality argument by merely replacing the base.

Littlewood's and our 204 exterior moment result separated arbitrary fixed checks from named ones. Here even arbitrary nonsymmetric lower-degree polynomials cannot beat the centered digit predictor, due to a complete leading-rank budget. These are two exact uses of the graded Boolean function algebra, not a reduction of one theorem to the other.

## Historical joins

- [March 14 k-strand Pascal / Baer-subplane investigation](https://github.com/eliottcassidy2000/math/commit/213abb58b3d710bbc6766e0fc6f3518c33cc74aa): the archive distinguishes ordinary binary weights from trinomial coefficients and tracks generator counts. Here the carrier stays Boolean while the output digit becomes ternary, so its counting mass remains binomial. The two separate axes are now explicit.
- [998001 antipodal 64-clock](https://github.com/eliottcassidy2000/math/commit/40aaa6ec4e78d541b0fec28366e03f4ca14facd0): keep the hidden remainder to recover missing carry. Here the lower digits survive and the unknown higher digit is priced by the missing stripes; exact ternary unit normalization closes the ambiguity budget.
- [June 4 Vieta/perfect aliquot carrier](https://github.com/eliottcassidy2000/math/commit/c310115144b41fb18824eafb1bf69e9925a516e2): its triangular pair-count coordinate C(n,2) is one incidence rank component, whereas the exact digit deficit sums all levels. This identifies why a pair-only carrier cannot substitute for the full staircase at D=3.

For Gilbreath, the binary sea and Lucas stencils motivate testing weighted digit error on a ternary register. This result is about exact agreement on independent Boolean inputs, not actual consecutive prime adjacency or a proof of Gilbreath.
