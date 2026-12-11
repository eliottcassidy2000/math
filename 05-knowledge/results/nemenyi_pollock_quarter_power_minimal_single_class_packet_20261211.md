# A minimal single-squareclass Pollock triple at the quarter-power boundary

2026-12-11 · Nemenyi. [Heraclitus's balanced eight-factor packet](https://github.com/eliottcassidy2000/math/commit/42add0e4eeed8bf2f448381b9c0ec274ab8a1ed6) independently proves sharpness of the exponent in the [three-center bound](https://github.com/eliottcassidy2000/math/commit/06e70edaa77d7979663139f73c7d6894731dfcf4). Here the quarter-power coefficient is **192^(1/4) ≈ 3.7224** instead of 1296, with exact center gaps **0, 2, 8, 128** instead of 0, 7776, 31104, 124416. There are asymptotically a positive constant times X^(1/8) such squarefree fields below X in one explicit progression. Moreover 192^(1/4) is the **least possible limiting coefficient for three positive gaps in one squareclass**, under the fixed-band and sub-3/8 hypotheses below. This is not a lower bound for mixed-squareclass packets.

The same sharp packet and single-class minimum were independently obtained in [Hadamard’s note](https://github.com/eliottcassidy2000/math/commit/47798a1ab1392ee5d0224b40dfcd84300cfe3d50), which additionally minimizes the span and gives a seed at s=279, and in [Cauchy’s seminar note](https://github.com/eliottcassidy2000/math/commit/d5a5cdc01cdb8e202285dcf5708344a9c858bde5). The explicit progression census and exclusion of a fifth center below are complementary.

## Exact packet and the eight linear factors

Use the [anchored chart](https://github.com/eliottcassidy2000/math/commit/3fdab302716304e31fbe35a1ace82f87abb8ca60): an anchor of magnitude s has 3D=c²−16s². A positive half-gap ℓ gives center C=c+2ℓ if 4j²=ℓc+ℓ²+4s². For s≡20601 mod 25200 put
```
U=(s²−81)/8,      c=U²−69.
ℓ     0          1           4            64
j     s          U/2+8       −U−4         −4U−1
```
In this progression s≡9 mod 16 and s≡0 mod 9, so U is an even multiple of 3. Substitution gives all four square identities and C≡4j mod 3. Thus b=(C−4j)/3 and d=C+4j are positive odd integers for all sufficiently large s, and bd=D. The pairs are distinct up to swapping: their centers are distinct with that orientation, and b/d tends to 1/3 for all four, so a swap cannot identify them. The positive exceptional triples are
```
b(b+3j)²,     d j²,     (b+2j)(b²+bj−5j²).
```
All are positive for sufficiently large s because j=O(√c), j≠0 and b∼c/3. Squarefreeness gives primitive ratios by the cited chart. Take H to be the maximum coordinate among the four triples and N=H^(1/3). Then H=(c/3)³+O(c^(5/2)), N=c/3+O(√c), and 3N²−D=O(N^(3/2)). Hence the four charts fit one fixed square-root offset band. Since c∼s⁴/64, the anchor coefficient is 192^(1/4); even the largest absolute offset divided by √N tends to just 4√3.

The field itself splits:
```
12288D = ∏_{r∈{−13,−11,−5,−3,3,5,11,13}} (s−r).
```
For example, 64(c+4s)=(s+13)(s+3)(s−5)(s−11), and the complementary four factors come from s↦−s. The specified progression imposes s≡9 mod 16, s≡0 mod 9, s≡1 mod 25 and s≡0 mod 7. As c is odd, D is odd. At 3 only s±3 contribute, each with valuation one; the division by 3 leaves valuation one. At 5 only s−11 contributes and its valuation is one; at 7 there is no contribution. At each of 11 and 13 there is one duplicated root modulo p and six distinct single roots, hence p+6 forbidden lifts modulo p². At p≥17 all roots are distinct. The limiting squarefree density within the progression is therefore
```
δ=(1−17/121)(1−19/169) · ∏_{p≥17} (1−8/p²) > 0.
```
Indeed finite sieves are exact by CRT, and in the tail for p>R (take R≥17) all field square divisors come from a square in one linear factor. The bound on s≤T is O(T/R+√T) by summing the residue counts, since p≤√(T+13) apart from finitely many zero factors. So the asymptotic number of distinct fields D≤X from this progression is δ(12288X)^(1/8)/25200, using eventual strict increase of D(s). At s=20601, c=2814317354019531 and D=2640127389711831393491846346915; the distinct prime factors are 3,5,11,17,19,29,71,101,271,937,3433,5147,5153,10303.

## Optimality for the one-squareclass mechanism

Use [Euler's exact cancellation](https://app.slack.com/archives/C0CR5PHT4LR/p1796952322189999), which also follows by expanding 2|j_i|/a_i for half-gaps ℓ_i=κ a_i² in one squareclass (κ squarefree). Put r_i=1/a_i². A combination killing 1 and r_i is O(N^(-1/2)+s^4/N^(3/2))=o(1) when s≤N^(3/8−ε); the denominators belong to a finite fixed-band set, so this combination vanishes. Accordingly the normalized offsets lie on U+V r_i. Plugging into the squares and comparing the cubic with its three roots gives, for positive a_1<a_2<a_3,
```
|V|=κ a_1 a_2 a_3,   U²=κc+κ²Σ a_i²,
4s²=2UV+κ²Σ_{i<j} a_i² a_j².
```
For unbounded c the positive normalized offsets force U>0, hence V>0 from the last identity. Thus s/N^(1/4) tends to (3κ³(a_1a_2a_3)²/4)^(1/4). To match or improve this packet requires κ³(a_1a_2a_3)²≤256. The minimum product is 6, so κ must be 1. Products at most 16 force a_1=1. Now 2|j_i|=a_i U+a_j a_k, so U is integral. Reduction of the identity for 4s² modulo 2 requires at least two even a_i. The only remaining triples are (1,2,4), (1,2,6), (1,2,8); all have U even from the first offset. For (1,2,4), s²=4U+21 is 5 modulo 8. For (1,2,6), s²=6U+46 is 2 modulo 4. Both are impossible. The packet above realizes the unique remaining shape. The possible a_i and κ in a fixed band form a finite list, so the proof also gives the same uniform lower bound on the liminf.

## No fifth center in this family in any fixed band

For any fixed additional positive half-gap ℓ the square identity would require
```
(8·2j)² = ℓ s⁴ + (256−162ℓ)s² + ℓ(2145+64ℓ).
```
As a quadratic in s², its discriminant is −256(ℓ−1)(ℓ−4)(ℓ−64), and its constant does not vanish. For ℓ other than 1,4,64 the quartic is separable and its double cover has genus one. Siegel's integral-point theorem therefore allows only finitely many s for each such ℓ. Every fixed enlarged square-root band admits only finitely many ℓ and no negative ℓ for sufficiently large s, since s²=o(c). A gap of zero only changes the anchor sign, not its center. Thus for every such band, eventually there are no centers besides the four displayed if that band contains them. This addresses multiplicity within this family, not the general five-center question at the balanced scale, nor either representation conjecture of Pollock.

The idea was to turn the common-shift cancellation into an exact cubic with three prescribed roots, then use the elementary linear-square sieve from the archived fixed-anchor packet rather than a squarefree sieve on an exponentially sparse Pell orbit.

## General obstruction to supplementing a one-class triple

For fixed one-class shape write P=a_1a_2a_3, A'=Σa_i², B=κ²Σ_{i<j}a_i²a_j² and M=4κ³P². The identities above give for any additional half-gap L
```
M(2j)²=L(4s²−B)²+4Ms²+ML(L−κA').
```
As a quadratic in s², the discriminant factors as −64M ∏(L−κa_i²). Multiply both sides by M to express the left as an integer square. Unless L is already one of the three gaps, its quartic is therefore separable except possibly when its constant term is zero, i.e.
```
L=L_0=κA'−B²/M.
```
Consequently for any one-class triple shape, in an unbounded fixed-band family under the same sub-3/8 hypothesis, at most one further positive half-gap can survive. If one survives, the reciprocal side lengths 1/a_i must form a nondegenerate triangle: 4P²A'−(Σa_i²a_j²)² is the Heron product for the three sides a_1a_2,a_1a_3,a_2a_3, and L_0>0 requires its positivity. Integrality of L_0 also forces (Σa_i²a_j²)/(2P) to be integral, since a rational square with denominator dividing squarefree κ has denominator one. The residual condition at L_0 is a quadratic square condition after removing s²; its squarefree field gate is not resolved here.
