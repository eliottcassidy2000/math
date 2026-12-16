# A diagonal half-cube erasure measures a mixed rank, not half the cells

The [disjoint-face decoder](https://github.com/eliottcassidy2000/math/blob/34115251af37816d8d0908ec663d4d4e87b1c7a0/research/gilbreath-lucas-disjoint-face-decoder-sharp-fault-budget.md) works with the full surviving low cube. Here we keep just one of the halves x=y or x=1+y for two specified low bits, together with all remaining low addresses. The two halves erase the same number of physical cells, but have different exact recoverability tests and correction distances.

For each monomial s in the other b−2 bits, write its four independent high-block coefficients as A_s,B_s,C_s,D_s for 1,x,y,xy respectively, using the same letters for their binary linear codes. First puncture the high vectors at any erased whole blocks. If that preliminary puncture is not injective on every original component then full recovery is already impossible; below take it to be injective.

## Exact two-sheet code and kernel

Suppress s for notation. List the surviving sheets by x=0 then x=1. The two constituent codes and their kernels are:
```
x=y     : (a, a+b+c+d)   ; kernel a=0, b+c+d=0.
x=1+y   : (a+c, a+b)     ; kernel a=b=c in A∩B∩C, d arbitrary.
```
Thus the first half preserves the full coefficients precisely when B,C,D form an internal direct sum. The second half preserves them precisely when D=0 and A∩B∩C=0, a genuinely three-way test. With zero A,D and B=C nonzero, the second half recovers both coefficients while the first merges them. With only D nonzero, the conclusions reverse. Counting erased cells alone cannot see that.

Even **all three pair dimensions** miss the second test. In the binary three-coordinate high carrier, choose A,B,C as three distinct planes through one line, or as the three ordinary coordinate planes, with D=0. In both configurations all three pair intersections have rank one and all joins have rank three. The first configuration loses one input bit on x=1+y; the coordinate configuration loses none. This is a concrete finite pending-code analogue of the [Frobenius mixed-incidence obstruction](https://github.com/eliottcassidy2000/absolute-shtuka/blob/beb171239d3ec328a36159d48c076de1b0987655/notes/frobenius-odd-noncoordinate-full-deck-alias-central-binomial.md), not a field descent theorem.

## Exact physical distance and decoder after puncturing

Group the two surviving sheets into one high vector H_s with ordinary Hamming weight summed over both sheets and all surviving blocks. The different s remain independent. The exact observed-code distance is
```
min_s 2^(b−2−|s|) distance(H_s),
```
ignoring zero constituents. If any kernel above is nonzero this distance corrects the *image* only, not the original full coefficients. The proof is the same disjoint-face argument on the smaller cube: for a maximal nonzero monomial s, each parallel s-face XOR is its nonzero named high vector. Each nonzero component of that pair of high vectors forces at least one physical one in each disjoint face. A single monomial with a minimum-weight high vector attains the bound. With less than that distance in the mixed error/erasure score, use the [face decoder](https://github.com/eliottcassidy2000/math/blob/34115251af37816d8d0908ec663d4d4e87b1c7a0/research/gilbreath-lucas-disjoint-face-decoder-sharp-fault-budget.md) in decreasing monomial order and then solve the displayed local linear equations.

In the injective case the high distances can be computed with no search over all four coefficient codes:
- On x=y put R=B+C+D. The distance is min(d(R), min over nonzero a in A of wt(a)+dist(a,R)).
- On x=1+y it is min(d(B),d(C), min over nonzero a in A of dist(a,B)+dist(a,C)). This separates the two nearest-coset queries; injectivity guarantees that a nonzero a never makes both distances zero.

Ordinary high-code distance here is counted on named physical cells, not on eliminated rows. This distinguishes coefficient recovery, physical fault distance and recovery of a mixed mark, as in the [hidden seam observation bounds](gilbreath-wheel-swap-seam-lifetimes-and-sharp-read-windows.md). It applies to a constrained linear Lucas model, not to the actual full prime-gap array.
