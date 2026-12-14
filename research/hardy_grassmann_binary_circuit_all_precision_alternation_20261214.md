# The full binary Grassmann circuit has exactly m−2 precision reversals

Start from the [mixed-return concept card](https://github.com/eliottcassidy2000/abstract-structures/blob/94e5853c7da45e00d03784aa73df861fdaaf5c4c/abstract-concepts/grassmann-circuit-two-plane-mixed-block-norm.md) and [Ramanujan's marked circuit orbit polynomial](https://github.com/eliottcassidy2000/math/blob/2f84386da7963096cae69c80d92e987a271fe4c5/research/ramanujan_grassmann_circuit_fixed_gap_but_equal_norm_rank_20261214.md). Keep the *same* m named binary transvections, m≥3. Let Δ_a be the log₂ image size of their full norm on two-planes minus that on complementary planes, modulo 2^a. At a=1 it is zero. At a=2,…,m, its sign is **(−1)^(m+a)**, with no zero. At a≥m it stays at the positive value Δ_m. Thus these finite marked actions exhibit an unbounded number of precision reversals, exactly m−2. This does not apply to arbitrary fields or replace the separate triangular Artin carrier calculation.

## Polynomial compression

Write D(X) for the signed *point-count* polynomial of the two charts, with orbit length 2^j marked by X^j and sign original minus dual. Let S=2^(m−1), e=1/S, c=2(1−e). The signed orbit-count polynomial by stabilizer exponent, divided by S, is Q(z)=z^m D(1/(2z))/S. Directly,
```
Q(z) = (e z−1)(2z−1)^m + (1−2z)(z−1)^m + c(z²−z/2).
```
For the reduction, set G_h=2^h−1. In Ramanujan's formula extend s_h=h at h=m temporarily; then H_h=1 and 2E_h=1−(−1)^(h−1). The resulting signed h-term inside D/S is binom(m,h)(−1)^(h−1)[G_h X^(h−1)+(G_m−G_h)X^h]. Sum the two terms by the binomial theorem and include the constant −G_m. This gives [(1−X)^m−(1−2X)^m]/X + (1−2X)^m−2^m(1−X)^m. Restoring s_m=m−1 adds G_(m−1)(X^(m−2)−X^(m−1)). Substitute to obtain Q.

Each full-norm orbit block has one nonzero Smith value, the stabilizer size. Thus Δ_a/S = [z^(a−1)] Q(z)/(1−z)^2. The constant is zero since Q(0)=0.

## Strict alternating signs

Use w=−z. Then
```
(−1)^m Q(−w)/(1+w)^2
 = −A(w) + B(w) − e w A(w)
   + (−1)^m c (w²+w/2)/(1+w)^2,
A(w) = (1+2w)^m/(1+w)^2,
B(w) = (1+2w)(1+w)^(m−2).
```
We show every coefficient of degree n=1,…,m−1 is strictly negative. Expand A by writing 1+2w=(1+w)+w. Through degree m−1 it is a sum of nonnegative terms, and
```
B = (1+w)^(m−2) + 2 sum_(i=1)^(m−2) w^i(1+w)^(m−2−i) + 2w^(m−1).
```
Subtracting termwise, [w^n](A−B)≥binom(m,n)−2 for 1≤n≤m−2 and equals m−2 for n=m−1. These lower bounds are at least m−2. The ewA term reinforces them. The absolute value of the last correction's coefficient is c/2<1 at n=1 and c(n−2)/2≤n−2≤m−3 at 2≤n≤m−1. This proves the strict sign and gives sign Δ_a=(−1)^(m+a). Finally Q(1)=0 and deg Q≤m+1. For n≥m, [z^n]Q/(1−z)^2 = Σ_j (n−j+1)Q_j = −Q'(1), since the highest omitted term at n=m has weight zero. For n=m−1 the omitted coefficient at j=m has weight zero and the term j=m+1 would have weight −1, so the formal sum alone does not settle saturation at m. Instead compare successive coefficients: at n=m the difference from degree m−1 is Σ_(j≤m) Q_j. In the binary formula Q may have a top term at degree m+1; its leading coefficient is e·2^m−2=0. Therefore deg Q≤m, the difference vanishes, and the plateau begins at a=m as claimed.

For circuit lengths 3, 4, 5, 6 the differences through a=m are respectively (0,−8,8), (0,10,−54,34), (0,−64,232,−312,104), and (0,98,−810,1862,−1546,278). The [BigInt replay](replay_hardy_grassmann_binary_circuit_all_precision_alternation_20261214.js) compares the compressed form with the projection-support orbit formula at each length 3 through 300 (44,849 strict sign checks). The mechanism is a binomial comparison after one sign change and two cumulative sums, rather than a new enumeration of Grassmannians. The marked finite norm does not construct an absolute shtuka.
