# An even number of CRT trace clocks makes an odd sparse Gilbreath cycle

This generalizes [Shannon's two exceptional 21-cycles](./shannon-gilbreath-sparse-overlap-uniform-width-and-two-21-cycles.md). In particular the construction gives six certified period-93 cycles at width 93 and budget 46. Each of these six cycles is killed by one extra slot at the same budget. This is a family of periodic parity histories, not a census of all period-93 or all width-93 histories.

## General construction

Choose a nonempty **even** number of pairwise coprime degrees d_i>=2. Write p_i=2^(d_i)-1 and P=product p_i; these p_i are pairwise coprime. In F_(2^d_i) choose a primitive element lambda_i, and a nonzero phase a_i. On the cyclic index j mod P define
```
w_j = XOR_i Tr_i(a_i lambda_i^j).
```
The trace sum on each component has 2^(d_i-1) ones and one fewer zero, since lambda_i^j runs over the nonzero vectors and the trace is a nonzero binary linear functional. Hence its signed bias sum is -1. The CRT makes the signed sum of the XOR equal the product of those signed sums, or +1; every phase therefore has precisely (P-1)/2 ones. An odd number of active components instead has (P+1)/2 ones and misses the strict half budget.

In a band the adjacent-endpoint equation is w_j=w'_j+w'_(j+1) for 0<=j<P-1, in F2. The new phases a'_i=a_i/(1+lambda_i) satisfy this equation even across the cyclic wrap. They lie at the exact same weight budget and hence are the unique permitted successor in the **open** band: the other linear solution is its complement and weighs (P+1)/2. No wrap condition has been assumed on arbitrary bands.

Let t_i be the multiplicative order of 1+lambda_i. The phase map has period T=product t_i, and the word map on phases is injective. To see injectivity, average the word over all CRT indices except coordinate i, over F2. Each other trace word sums to zero because its number of ones is even, while averaging a fixed bit over an odd number of points leaves the bit. The isolated trace word determines a_i by nondegeneracy of the trace pairing. Thus there are exactly P/T cycles of period T *within the selected primitive-factor class*. If each p_i is prime, then 1+lambda_i is neither 0 nor 1 and its order is p_i, so there is exactly one full-period cycle for each selection of primitive factors (polynomials counted up to conjugacy).

## No extension by one slot at fixed budget

All phases have used their entire budget. In a one-slot wider band with the same budget the new slot must stay zero, so the overlap equation would make the old last slot constant in time. It is not constant. For a single component, let mu=(1+lambda_i)^(-1). It generates its entire field over F2, because lambda_i can be recovered rationally from mu. If the temporal sequence Tr(c mu^j) were constant for c!=0, subtracting consecutive terms would force Tr(c(1+mu)mu^j)=0 for every j. The powers of mu span the field, contradicting nondegeneracy. The temporal component periods divide the pairwise coprime p_i, so CRT lets one component change while the others are fixed. This proves variation of the old last slot and rules out keeping an entire old cycle at width P+1. It does not classify the other states at that width.

## Exact 93-slot example

Choose degrees 2 and 5. Their orders are 3 and 31, both prime. The six primitive degree-five polynomials have coefficient masks 37,41,47,55,59,61 (bit i is the coefficient of X^i); each gives a distinct period-93 orbit at weight 46. Distinct factor choices cannot describe the same word, since CRT projection isolates the degree-five trace sequence and its minimal recurrence. A direct finite replay enumerates polynomials by checking that multiplication by X cycles through every nonzero five-bit vector. Then it forms the length-93 trace XOR with the 011 period-three word, repeatedly recovers the successor by the two possible prefix integrations, and checks the wrap, the weight 46 and the first return at 93. This took six 93-step orbit scans, not a search through the full width-93 state space.

## Archive crosswalk

* [Berggren T4 and CRT clocks](../01-canon/theorems/THM-3364-cyclotomic-boolean-clocks-berggren-t4-xor-and-crt-phase.md): named primary phases must be kept before combining their binary words. Here CRT projection proves that one pooled history retains each component.
* [Sparse cyclotomic mask clocks](../05-knowledge/results/slack_seminar_sparse_cyclotomic_mask_brownian_clock_20261210.md): a sparse output is compatible with a nontrivial deterministic phase state. The exact signed weight is the observation here, not a covariance or a probabilistic decay statement.
* [Tournament converse and the character of two](../05-knowledge/results/character_of_two_records_20261111/README.md): the historic 7/21 correspondence concerns whether a pooled count lifts to an actual structure. These are actual parity orbits at 21 and beyond, but no transfer to tournament Hamilton-path counts has been established.

The proof establishes wide exceptional sparse histories for an explicit width-dependent budget. It neither contradicts the fixed-budget width cutoff nor supplies a sequence of actual consecutive primes realizing any such history.
