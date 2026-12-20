# One retained return asymptotically identifies arbitrary fixed Moore torsion indices

Follow [Neményi's triangulated Moore bank](https://github.com/eliottcassidy2000/math/blob/48503e02eb41ee7ec6e75f6a3efbea6e9d2df6f1/research/nemenyi-gilbreath-triangle-mask-moore-torsion.md) and the [tetrahedral full-permutation law](https://github.com/eliottcassidy2000/math/blob/65eef08c095a42269d445b725734fe629031dcdf/research/heraclitus-gilbreath-tetrahedron-full-permutation-return-law.md). The following is an exact conditional law and an asymptotic identification result, not actual prime adjacency.

## Conditional last-face return

Omit one face of the disk before its boundary is identified by degree m to the base circle. Condition on all other face holonomies being identity. After the spanning-tree gauge, the remaining assignments are homomorphisms from the punctured Moore complex. Its disk-with-one-face-removed retracts onto its outer boundary (or collapses by the dual-tree elimination), so the resulting complex retracts onto the base circle and has free cyclic fundamental group. The missing face boundary represents the m-th power of its generator, up to orientation and conjugacy.

Thus the missing boundary's conjugacy class is exactly the class of U^m for uniform U in G (inversion leaves its law unchanged). Unconditionally a single face has uniform group return. Conditional on the other passes, the exact total variation between the last-face class law and the original uniform-group class law is
```
1 − |{g^m:g in G}|/|G|.
```
Indeed the power-map probability of each value is an integer root count divided by |G|; its nonzero probabilities are at least the uniform probability. Consequently the support test is optimal, and passing to conjugacy classes does not change TV because root counts are constant on classes. For G=S_n, [Pouyanne's 2002 theorem](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v9i1r3) gives complementary mass C_m n^(phi(m)/m−1)(1+o(1)) for fixed m≥2. This known power-image asymptotic is being applied to the bank, not claimed as new.

## Distinct exponents can all be distinguished, even with the same prime support

For a permutation v let c_l(v) be its number of l-cycles. The classical root criterion (also in Pouyanne's paper) is that v admits a k-th root iff
```
d_k(l) divides c_l(v) for every l,
d_k(l)= product_(p|l) p^v_p(k).
```
A cycle of length L splits under the m-th power into gcd(L,m) cycles of length L/gcd(L,m), which proves necessity. For sufficiency, a packet of d_k(l) l-cycles can be obtained from a single cycle of length l*d_k(l) because gcd(l*d_k(l),k)=d_k(l), and the different packets are disjoint.

**Claim.** If k does not divide m then
```
P(U_n^m admits a k-th root) -> 0
```
for uniform U_n in S_n. If k divides m this probability is identically one. Hence for every distinct fixed pair m,k their power-class laws have TV tending to one, including m=2,k=4 or m=6,k=12. A finite bank of candidate torsion indices containing the true index is consistently identified by a single retained cycle partition: select the largest candidate (by integer value) whose root criterion passes.

**Proof.** Pick p with a=v_p(m)<v_p(k). Choose positive integers t coprime to pm. For output length l=p*t, the input length L0=p^(a+1)*t maps to precisely p^a copies of l under the m-th power. The other possible input lengths are L=l*d with d|m and gcd(l*d,m)=d. These form a fixed finite number of possibilities, all multiples of t; their sets are disjoint as t varies because every input length maps to a unique output length. Consider the event that U_n has exactly one L0-cycle and no cycles at any other length mapping to l. It forces c_l(U_n^m)=p^a, which fails the k-root criterion.

For any finite list of distinct fixed lengths, the cycle counts of a uniform permutation converge jointly to independent Poisson variables of means the reciprocal lengths. This follows directly from the joint factorial moments: the expectation of the product of (c_l)_(r_l) is product l^(−r_l) as soon as sum l*r_l ≤ n, by counting disjoint marked cycles; these are the Poisson factorial moments. For a fixed finite collection of t's the failure events therefore converge to independent events with probabilities
```
(1/L0) exp(−sum_(L maps to l) 1/L) >= const_m,p / t.
```
The harmonic sum over t coprime to pm diverges. For any finite initial part of that list, the limsup in n of the success probability is at most the product of (1−const/t) over that part. Sending the list length to infinity makes this bound zero. This establishes the claim without any uniform Poisson approximation or exchange of a growing list with the limit.

For distinct m,k, at least one fails to divide the other. The support test for that index separates the corresponding power-class laws with error tending to zero. With a finite bank, the union bound removes every candidate not dividing the true m, while all divisors pass deterministically.

## Numerical illustration (not needed in the proof)

Partition enumeration weighted by prod_l 1/(l^c_l c_l!) gives the following failure probabilities for the k-root criterion on U_n^m:
```
n       2->4       4->9       6->12      3->2
10      .312500    .506173    .312500    .656250
20      .439453    .600975    .423828    .744954
30      .480566    .659891    .467871    .798876
40      .521468    .687843    .506935    .819979
```
The packet transformation is c'_(l/gcd(l,m)) += gcd(l,m)c_l. Floating-point summation of input partition weights agreed with 1 to 3e-14 throughout. Exact proof above is independent of the illustration.

The distinction is between an identity read, a full conjugacy read, and an absolute arithmetic transport. It does not construct descent or prove a Gilbreath bound.
