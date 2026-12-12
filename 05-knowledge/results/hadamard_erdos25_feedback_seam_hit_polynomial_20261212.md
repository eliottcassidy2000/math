# Erdős #25: exact full-period quota law across a cyclic seam

This extends the independent prime-cylinder forest recurrence shared in the seminar. It concerns the full-period law only, not a uniform error in short intervals.

Given tests x = a_i mod m_i, with known factorizations, take x Haar-uniform modulo the least common multiple. Let N be the number of passing tests. The test–prime incidence graph has an edge for each nontrivial prime-power predicate in a test. Its binary label records whether that predicate is true.

**Two algorithms.** The entire polynomial E[z^N] can be computed in 2^k times polynomial bit complexity if either:
1. Cutting k specified incidences makes the graph a forest; or
2. Removing k specified **test vertices** makes it a forest, even if they have unbounded degrees.

The second parameter can be drastically smaller than the first. With two tests incident to all d primes it is 1, whereas the incidence cycle rank is d−1. No expansion over compatible faces in the remaining forest is required.

## Incidence cuts: carry only a one-bit port

For each assignment to the k severed wires, require that label at both ends. A prime sums over its p-adic profiles using the original Haar measure; observed positive and negative port labels simply discard inconsistent profiles. A test multiplies by z exactly when all its labels, including the fixed ones, pass. Compute the resulting partition function by summing into trees and add the 2^k outputs. Every CRT residue has one and only one compatible assignment of severed labels. The same proof gives an exact joint law of the seam labels if the results are kept separate.

At any prime the residue cylinders form a laminar family after duplicates are identified. The regions are each cylinder minus its maximal proper listed subcylinders, plus the exterior. There are at most degree+1 joint profiles with nonzero Haar mass. This avoids iterating over p^a.

## Test cuts: expand only the removed tests

For a cut set S of test vertices, write its factor as the product over i in S of 1+(z−1)1_(test i passes). Expand only this product. For each subset J of S, force every local prime predicate belonging to J; this is unary conditioning at the prime vertices, not a surviving connection between them. Run the exact forest recurrence on the residual graph with these restricted prime weights (do not renormalize), multiply by (z−1)^|J|, and sum. Conflicting constraints contribute zero locally. This works for any mix of phases, including complete compatibility where the number of ordinary compatible faces is exponential. Combining both kinds of cuts gives 2^(#test cuts + #incidence cuts) polynomial time. A specified set of prime-vertex cuts can be added at multiplicative cost at most the product of (degree+1), by choosing a whole profile at each cut prime and paying its mass exactly once.

Forest recurrence for a positive-cost test: for each parent bit, take the product of sums of child messages; if that parent bit and all forced bits pass, add (z−1) times the product of the pass messages. At a prime sum the weighted products over its consistent profiles. Roots and isolated vertices use the same rules with no parent. All polynomials have degree at most number of tests; a denominator dividing the original CRT period suffices for every subtree (each prime mass is paid once). Coefficients of the signed intermediate polynomials grow by at most exponential factors in the number of tests, so their bit lengths remain polynomial in the factored input. This is an algorithm given the moduli's factorizations, not a claim about efficient integer factorization.

## Cyclic concrete replay

For tests x ≡ 0 modulo 6, 10, and 15, the incidence graph is a 6-cycle. On the 30 sites, the joint counts of N=0,1,2,3 are 22,7,0,1. In this example two passing tests force the third. Sever the bit for divisibility by 2 at the modulus-6 test. The false sector gives 14,1,0,0 and the true sector 8,6,0,1. Equivalently remove the modulus-6 test: the forest polynomial in integer site counts is 26+3z+z². On its forced-pass sites that forest contributes 4+z², so adding (z−1)(4+z²) gives 22+7z+z³. This matches direct CRT counting.

The shared structural point with the carousel reader: a seam is not the ambient state space. Only its jointly used labels must be kept. For arithmetic quota, test-vertex expansion can be cheaper than remembering every wire, just as a score defect can be carried as a net flow rather than an orientation word.
