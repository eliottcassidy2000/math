# Exact erasure threshold for a near-scalar cubic clock

This extends [Littlewood's unequal-time Smith law](./littlewood-chan-pak-unequal-step-cubic-smith-defect.md) from three reads to a whole puncture bank. No claim about a specific marked orbit or Chan–Pak prime attainment is needed.

Use the same near-scalar unramified cubic stride λ=a(1+p^hβ), one primitive read ℓ and their hypotheses on p,h,β. Use a finite set S of distinct integer read times, and write v=v_p. The whole bank is the matrix with rows ℓ∘λ^t for t in S. For |S|≥3, let a0 be the minimum pair gap valuation. In the common residue class mod p^a0, partition S by residue mod p^(a0+1).
- If at least three buckets are occupied, put b=a0.
- If exactly two buckets are occupied, put b equal to the minimum gap valuation inside either bucket, ignoring empty pairs.

Then the full bank has Smith exponents (0,h+a0,2h+a0+b). In particular a *single* three-read subbank attains all three exponents at once. Choose one time in each of three buckets in the first case. In the second take a pair with gap valuation b in one bucket and one time from the other.

## Proof

The valuation of the two-row determinantal divisor is h+a0, by translating the two times to 0 and their difference and using the normalized first difference in Littlewood's proof. Translation is a unimodular domain operation since the stride is a unit, including for negative times. For a triple, the three gap valuations are of the form (a,a,b') with b'≥a. Littlewood's formula gives determinant valuation 3h+2a+b'. If at least three buckets are occupied the minimum is plainly 3h+3a0. With exactly two, any triple crossing the buckets has a=a0 and b'≥b, and one attains equality. A triple in just one bucket has all gaps of valuation at least b and cannot beat it. This proves the Smith exponents by determinantal divisors.

## Erasures with distinct physical reads

Let k>2h be the target precision and B=k−2h. Call a subset dangerous if some primitive state passes all its reads mod p^k. Let D be the larger of the following occupancies in the original time bank:
1. The largest single residue bucket modulo p^ceil(B/2).
2. For each integer 0≤a<ceil(B/2), and for each parent residue class mod p^a, the maximum total occupancy of **two** residue buckets mod p^(B−a) whose parent is this class but whose mod-p^(a+1) children are different. Ignore missing bucket pairs.

Then D is exactly the maximum size of a dangerous subset. In particular the bank with E erased reads excludes all primitive states precisely when |S|−E>D. If k≤2h, every bank is dangerous, so no number of read times suffices at that precision.

For the proof, a bank with at least three times is dangerous iff a0+b≥B. If a0≥ceil(B/2), it fits entirely in one class of type 1. Otherwise at least three occupied children would force b=a0 and 2a0<B, so it must occupy exactly two. Each of those children can use only one mod-p^(B−a0) bucket, since all within-child pairs must have valuation at least B−a0. Conversely a set in one allowed coarse bucket or in an allowed pair always has enough Smith defect. Sets of size at most two have a primitive kernel for dimension reasons and are covered by the same description: if a pair does not share a coarse bucket, use its pair valuation as a. Thus the formula covers all cases, including the decision boundary.

Example: p=5, B=3, S={0,1,…,49}. Single mod-25 buckets have 2 times. At a=0 there are two noncongruent mod-125 times in different children, occupancy 2. At a=1 two mod-25 buckets in one mod-5 parent attain occupancy 4, for example {0,25} and {5,30}. Therefore D=4. Any five retained times rule out a primitive state, but four do not suffice. This is a lifted version of the finite puncture-bank distinction: robustness depends on which residue branches remain, not just on the number of reads.
