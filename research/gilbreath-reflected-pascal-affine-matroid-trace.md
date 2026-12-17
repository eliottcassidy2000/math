# Exact reflected Pascal trace for two pairs and affine defects

The [sparse trace frontier](https://github.com/eliottcassidy2000/math/blob/54c116be35cf973dcb7d45d5a254f3526876bcdf/research/gauss-gilbreath-reflected-pascal-frontier-through-23.md) bounds how few reflected mismatches a short trace can hide. This goes in the opposite direction: for exactly two reflected pairs the optimal number of differing reports is known at **every** dyadic width, and there is a matroid formula whenever the mismatch support is affine.

Let K=2^m. Write z for the binary address and a(z)=x(z)+x(z+1) in F₂, with 1 the vector of all ones, so a records the reflected mismatches. Lucas plus binary zeta inversion makes the boundary disagreement trace the reduced Boolean coefficient vector of a. Equal input endpoints mean a(0)=0.

**Two-pair theorem.** For m≥3, exactly two mismatched reflected pairs with equal original endpoints require at least

    2^floor((m-1)/2) + 2^ceil((m-1)/2) - 2

differing boundary reports, and attain this number. At m=2 both pairs cannot mismatch with equal endpoints. The minima at m=3,...,7 are 2,4,6,10,14.

## Separate the two independent complements

Two reflected pairs make an affine plane x+span{1,v}, with v neither zero nor all ones. Split the coordinates into its nonempty support and complement, of sizes a,b with a+b=m. The plane consists of an arbitrary independent choice of either x's pattern or its complement in each block. For a block of size s and an initial pattern of weight w, the indicator of these two choices has exactly

    J(s,w)=2^w+2^(s-w)-2

monomials: both singleton indicators contribute the full monomial, which cancels, and their other monomials are disjoint since containing both complementary patterns requires containing the whole block. As the blocks use disjoint variables, the exact trace weight is the product of their two J values. Minimizing each gives g(s)=J(s,floor(s/2)). One has g(a)g(b)≥g(a+b−1): put h(k)=g(k+1), note h(0)=1, h(k+1)≤2h(k), h(k+2)=2h(k)+2, and induct on the first argument of h(x+y)≤h(x)h(y). A singleton block and a balanced (m−1)-block attain equality. The latter contains neither constant pattern for m≥3, enforcing equal original endpoints. For m=3 through 7, all 2,547 eligible two-pair masks were also checked by direct binary zeta transform.

## General affine support: independent spanning sets of the target

Write the support as Hx=b over F₂, with H of full row rank. Complement symmetry means H1=0; equal endpoints means b≠0. A trace coordinate indexed by S is nonzero precisely when the columns of H indexed by S are independent and their span contains b. Indeed that coefficient is the parity of solutions restricted to S. It is zero if inconsistent, and otherwise the number of solutions is 2^(|S|−rank H_S). This retains the marked target b; column ranks by themselves are insufficient. Every complement-symmetric mask is realized by some binary input: pick one of each reflected pair, assign it a, and give the other zero.

The dual formulation partitions physical coordinates into equal nonzero evaluation functionals on the direction space of the affine support. (All evaluate to one on the all-ones direction.) If the distinct functionals are independent, its trace weight is exactly the product of J(s,w) over the resulting blocks. In dimension k with k distinct block types, the same submultiplicativity proves minimum g(m−k+1), subject to m>k; the optimal construction has k−1 singleton blocks.

**First nonproduct case.** For direction dimension three and four distinct block types, those types form the sole four-term relation, so the allowed block choices have one even parity relation, or a specified parity e if the reference patterns were chosen independently. For block i of length s_i and weight w_i, put

    S_i=2^(s_i-w_i)+2^w_i-2,       T_i=2^(s_i-w_i)-2^w_i.

The exact trace weight is

    (prod S_i + (-1)^e prod T_i)/2 + sum_i prod_(j≠i) S_j.

In one block a reduced monomial can be exclusive to the first pattern, exclusive to the second, shared (only the full monomial), or neither. Their exclusive counts are 2^(s_i−w_i)−1 and 2^w_i−1. With no shared block, project the product of exclusive counts to parity e, giving the first term. With exactly one shared block one of its choices must be used to meet parity, giving the sum. Two shared blocks or more leave an even number of choices and cancel. All 24,954 parameter cases with four block lengths in [1,4] and total width in address bits at most 10 agree with direct binary zeta transform. This statement is about affine four-pair masks, not arbitrary four-pair masks.

## Archive links

- [The conductor-local integral projector](https://github.com/eliottcassidy2000/math/blob/5c5d26461212d4f57343159799cb0592e204c3f8/research/grh-primitive-slice-exact-denominator-and-integral-image.md) tensors independent physical fibers before projecting; in the affine defect, the single four-block circuit produces the exact nonproduct correction.
- [Geodesic physical triangle reads](https://github.com/eliottcassidy2000/math/blob/8ea507f37b1784ab2bac996ee4af89e3f7ef59c4/research/geodesic-two-route-exact-single-triangle-read-cost.md) prices intersections of two actual masks, not anonymous rank; here the evaluation-functional classes do that job.
- [Cyclotomic split-ideal walk](https://github.com/eliottcassidy2000/math/blob/b5a0dd6428b1eed91377e86953d8768e3b265de8/research/cyclotomic-real-target-norm-ideal-walk-and-seventeen-step.md) keeps a target throughout the local choice problem. The affine trace similarly detects the *marked* b inside the chosen column span, not just independence.

The exact formula is for binary strips; integer absolute differences on the actual prime row are not reduced to this class.
