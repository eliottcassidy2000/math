# Noisy multiface testing: sharp number of linear-height reads

Combine the [Hankel determinant decoder](https://github.com/eliottcassidy2000/math/blob/4f1530fdee634499a650c368d8eaf3c20e428639/research/gilbreath-multiface-all-thresholds-sharp-exponent-hankel.md) with the [prime-tag error-correction viewpoint](https://github.com/eliottcassidy2000/math/blob/b44bf876a3dd9a084b0e639421be8c08fcb10383/research/riemann-kummer-mixed-order-fault-budget-odd-tags.md). Fix d pinned primes, 0≤s<d, and T=log X. The test is whether at most s of the d excess exponents are positive under product cap X. Write h=min(d,2s+1).

With fixed t wrong reports and f flagged erasures, among fixed additive banks with O(T) symbols per report the optimum number of physical reports is exactly

    h + 2t + f

for sufficiently large T. The threshold uses only one bit of output: this is not a full-recovery requirement. A single odd order q of size O(T) can be used for every read; the physical read primes can all be distinct.

## Lower bound

Two inputs of opposite status must be separated in at least 2t+f+1 positions; otherwise erase up to f disagreements and split the remainder into two sets of at most t to produce one transcript compatible with either input. So after puncturing any 2t+f positions the remaining reports are a clean additive test. If the bank has at most 2t+f total positions the criterion already fails. Otherwise the padding lemma of the companion note forces Ω(T^h) distinct transcripts in every remaining bank: it must distinguish every point of a fixed h-coordinate face with a constant height reserve. If the original length is at most h+2t+f−1, the output after puncture has O(T^(h−1)) possible values, a contradiction. More generally the product of the alphabet sizes of *every* retained subset of size N−2t−f is Ω(T^h).

## Construction

Choose an odd prime q larger than N=h+2t+f and the maximum value of any digit in the Hankel construction. Each digit is O(T), so Bertrand's postulate allows q=O(T). Use raw exponent digits if h=d, or the h moments otherwise. Interpret those h digits as polynomial coefficients in F_q. Evaluate the polynomial at N distinct F_q points. Every evaluation is an additive linear form on the original exponents. Distinct message polynomials can agree on at most h−1 sites; thus their evaluations differ at least 2t+f+1 times. Decode the clean coefficient vector, read its canonical representatives as integers, and apply the Hankel determinant (or just count raw positive digits). For each evaluation row, odd-order Kummer independence realizes the row at infinitely many auxiliary primes; choose distinct primes and assign zero coefficient to every unpinned prime in the fixed support.

For four or more pins, accepting at most one positive excess requires three ordinary linear-height reads and five to correct one wrong report, regardless of how many pins there are. The first three moments detect rank one via m_0m_2−m_1². Higher-order packing constants, adaptive budgets, and deterministic prime-run estimates are separate questions.
