# Conjecture 16 (Chang–Chen–Qu–Wang–Zhang, 2011): independent parity certificate and unbounded overlap-defect family

2026-12-22. Discovery credit: Hardy found the fourteen-column witness; Parmenides and Erdős independently replayed and checked the published conjecture, and Erdős published [the 81-case certificate and mixed-exponent extension](https://github.com/eliottcassidy2000/math/blob/6286fc3273c73a513b611c0937153b92e9303bcc/research/erdos-independent-davenport-conjecture16-counterexample-infinite-family.md). I independently enumerated all 16,384 position subsets and checked the primary paper. Below is a different 15-row parity-obstruction certificate and the unbounded defect amplification. Priority against later literature is not established.

## Target and independent verification

Primary: [On the number of subsequences with a given sum in a finite abelian group, EJC 18 (2011), P133, Conjecture 16, p.8](https://www.combinatorics.org/ojs/index.php/eljc/article/download/v18i1p133/pdf/). Its assumptions are: G finite abelian, the Davenport constant drops by at least two for every quotient by a subgroup of order two, the sequence omits zero, and the number of zero-sum position subsequences (including empty) equals 2^(|S|−D(G)+1). The conjecture predicts exactly the exponent's number of pairwise disjoint minimal nonempty zero-sum subsequences.

Hardy's actual C4^4 sequence, coordinates mod4:
```
1000 0100 0010 0110 1330 1330 0001 0001 3123 3123 1011 1011 2111 2111
```
Direct independent exhaustive verification gives precisely masks 0,3854,12494,16320, with bit 0 marking column 1. The nonempty masks are A={2,3,4,9,10,11,12}, B={2,3,4,7,8,13,14}, C={7,8,9,10,11,12,13,14}. None contains another; every pair intersects. All three are minimal and no two disjoint.

### A small parity-only table with integer residual checks

Encode a 4-bit residue vector by bits 1,2,4,8 in coordinate order. The four singles have ordinary selection mask s, and the parity of the five paired selection counts has mask p. Their parity columns are 7,8,11,13,14. Given p, the parity equations force two possible singleton masks s if p has even parity in its last four bits, otherwise none. For each p≠0 with solutions, compute h=(sum of selected singles + one copy of each odd pair)/2 mod2. Each even pair can add either zero or twice its original column, so the remaining constraint is that h lies in the span of the parity columns of the even pairs. The following table gives one common obstructing linear functional f: its dot product with both possible h is 1, and with every parity vector of an even pair is 0.
```
p | s1,h1 | s2,h2 | f
1 | 7,1 | 9,1 |7
6 | 3,6 | 13,2 |11
7 | 4,4 | 10,6 |12
10| 5,13|11,15|13
11| 2,9 |12,13|10
12| 6,2 |8,2  |6
13| 1,5 |15,3 |1
18| 6,15|8,15 |14
19| 1,8 |15,14|9
20| 5,3 |11,1 |5
21| 2,7 |12,3 |2
24| 3,14|13,10|3
25| 4,12|10,14|4
30| 0,11|14,13|6
31| 7,10|9,10 |2
```
Here each dot product is binary. This eliminates every odd-pair choice without a 14-bit search. At p=0 the singleton masks are 0 and 14, whose residuals h are 0 and 6 respectively. The five pair parity columns have rank four: their kernel masks are 0 and 30, and the two preimages of 6 are 12 and 18. This leaves the four actual subsets above, because every selected pair occurs either twice or not at all.

## Davenport hypothesis

For a finite abelian 2-group with cyclic factor orders n_i, D(G)=1+Σ(n_i−1). Lower bound: the sequence with n_i−1 basis copies in component i is zero-sum-free. Upper bound: F2[G] is the truncated polynomial algebra in variables X_i−1, with each (X_i−1)^(n_i)=0. A product of more than Σ(n_i−1) elements of the augmentation ideal vanishes; applying it to the factors 1−g for sequence terms contradicts empty subset being the only zero sum (its group-algebra coefficient would be 1). This proves the formula.

In C4^4, D=13, and each quotient by an order-two subgroup is C4^3⊕C2, with D=11. All terms of Hardy's witness are nonzero. The length is 14, so the required equality count is 2^2=4, whereas there are three pairwise intersecting minimal supports. The published universal implication is false.

More generally if all cyclic factors of a finite abelian 2-group have order at least4, quotienting by any order-two subgroup reduces exactly one factor order 2^a to 2^(a−1) after an automorphism. Choose a smallest-exponent nonzero involved coordinate; a homomorphism from that factor to a larger involved factor sends its order-two element to the larger factor's order-two element, so successive triangular shears remove all other coordinates. The Davenport drop is 2^(a−1)≥2.

## Unbounded failure of the predicted number AND disjointness

Take r independent copies of the actual rank-four gadget in G=C4^(4r)⊕H, where H is any finite abelian 2-group with all cyclic factors of order≥4. Append in H one block of n_i−1 basis copies per factor, or n_i copies for J of those factors. With r≥1:
```
|S|−D(G)+1 = 2r+J,
N0(S) = 4^r 2^J = 2^(2r+J),
number of minimal nonempty zero sums = 3r+J,
maximum number of disjoint minimal zero sums = r+J.
```
Proof: zero-sum masks are direct products, because factors carry independent actual coordinates. Any nonempty mask supported in more than one factor contains a shorter nonempty zero sum in one factor, so all minimal masks lie in a single block. In each rank-four gadget there are exactly three intersecting minimal masks; one and only one can be used in any disjoint family. Each full basis block contributes one disjoint atom; each incomplete block contributes none. This proves every formula and preserves the quotient-gap hypothesis from the preceding paragraph.

Thus the count defect r is unbounded and the maximum disjoint packing can be only HALF the conjectured count (take J=0). It isn't an isolated rank-four abnormality, nor simply one extra atom in arbitrary high rank. All gadgets satisfy the extremal equality exactly.

## Three archive routes (not part of the disproof)

- [Ordinal Chan–Pak atom factorizations](https://github.com/eliottcassidy2000/math/commit/f08e0e470001c71977bc7e16807c10dc7ff6ef44): literal irreducible atom counts and physical factorizations are different questions. Here count and disjoint packing differ even at exact zero-sum saturation.
- [Pollock overlapping-hole Vitali atom](https://github.com/eliottcassidy2000/math/commit/3bdea23146d234ad839543412b7b75ee1eea141e): overlapping marked supports can carry distinct local repairs despite shared cells. Here the intersecting triple is the actual obstruction to disjoint collapse.
- [Divisor atom zero-product matching](https://github.com/eliottcassidy2000/math/commit/87f780728b13e8d184fa398b3b4baecb96468e1d): distinguish availability of pairwise zero-products from the packing of distinct primitive witnesses. Here the minimal-support intersection graph is r disjoint triangles and J isolated vertices, making the disjoint-pack defect exact.

This refutes Conjecture 16 as published, with independent counterexample verification and unlimited amplification. It is not a disproof of a conjecture about the Davenport constant itself, Conjecture 17 in that paper, or the Erdős docket's separate open problems.
