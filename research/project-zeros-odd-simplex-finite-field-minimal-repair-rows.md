# Odd simplex flags: optimal repair on 2q rows from finite-field signs

The [five-flag rational obstruction](./project-zeros-five-flag-gram-triple-gluing-sharp-obstruction.md) gives a sharp continuous repair and the [complement-tax refinement](./project-zeros-k5-integral-refinement-complement-tax.md) studies exact intermediate integer rungs. Here is the analogue at the **first level attaining the continuous optimum**, for every odd prime power q≥5. It also isolates a real q≡1 versus q≡3 mod 4 split if complement-paired rows are required.

## The flag and its continuous obstruction

For any odd n≥5 put
    V=Q^(n−2)⊕Q^n⊕Q^n⊕Q^(n−2).
Flag i has upper subspace equal to the first Q^(n−2) plus the graph of multiplication by the rational number i on the middle Q^n. Its rank is 2(n−1) out of 4(n−1), and every pair intersection has rank n−2. The fair pair sign correlation is −1/(n−1), the regular-simplex Gram value. The sum of n signs is odd, so these pair laws cannot all be realized: the putative second moment of their sum would be zero. All proper subsystems do glue. On n−1 signs mix the balanced uniform law, of correlation −1/(n−2), with independent fair signs using balanced weight (n−2)/(n−1), then restrict further if desired.

A deterministic n-sign row disagrees on at most (n²−1)/4 edges. Thus the most uniform pair agreement correction moves the disagreement probability from n/[2(n−1)] to at most (n+1)/(2n). The uniform balanced law (row sums ±1) attains that value in every pair, so the exact continuous repair in worst-pair total variation is 1/[2n(n−1)]. Equality forces every pair to have exactly the stated disagreement probability and every row to be balanced, since the average already saturates the cut ceiling.

## Sharp finite-field realization

Now n=q is an odd prime power. In F_q let Q and N be the nonzero squares and nonsquares, each of size k=(q−1)/2. Use one sign column for each field element, and make 2q rows:

* for each translate of Q, let its points be the positive signs;
* for each translate of N, let its points be the negative signs.

Each column is fair: it is positive k times in the first bank and q−k times in the second. Every row is balanced. For distinct points with gap g, the total number of translated *minority* sets containing both is

    Σ_x [1_Q(x)1_Q(x+g)+1_N(x)1_N(x+g)]
      = (q−2 + Σ_x χ(x)χ(x+g))/2
      = (q−3)/2 = k−1.

The character sum is −1, e.g. rescale to g=1 and count solutions of y²=x(x+1) using (2x+1−2y)(2x+1+2y)=1. Each column lies in 2k minority sets. Thus the disagreement count for every pair is 4k−2(k−1)=q+1, attaining the continuous optimum on exactly 2q fair rows. Conversely any such row count is even by fairness and divisible by q because (q+1)/(2q) is reduced with denominator q. Thus **2q is the smallest possible row count**.

If the row collection must be complement-paired, the minimum is **2q for q≡3 mod 4 and 4q for q≡1 mod 4**. To see the obstruction, suppose one has q complement pairs. Choose the size-k minority block from each pair. For each distinct columns i,j the number of those blocks containing exactly one is (q+1)/2=k+1. If r_i is the total incidence of column i in the q blocks, summing this last equality over j≠i gives (q−2k)r_i+qk=(q−1)(k+1), hence r_i=k. Therefore every pair lies in (k−1)/2 blocks, impossible when k is even. This rules out 2q rows and the divisibility rule makes 4q the next possible size; duplicating the above construction with all complements attains it. If q≡3 mod 4 the translates of Q alone already have r_i=k and pair frequency (q−3)/4: the extra character terms χ(g)+χ(−g) cancel in the usual product expansion. Pair each translate with its complement to attain 2q.

For refinement of the original q-flag ambient dimension 4(q−1), the smallest multiplier attaining the continuous optimum is **q**, with or without the pairing constraint. Divisibility gives the lower bound since q is coprime to 4(q−1), and 4q(q−1) permits repetitions of either minimal bank. This is a construction at the optimal rung, not a claim that all intermediate prices agree with the q=5 table.

The [cyclic class-clock atlas](./first-25-cyclic-class-clocks-exact-tournament-frame-cost.md) preserves a marked cyclic sign frame, the [Moore cut defect gap](./moore57-near-optimal-cuts-first-six-deficits-excluded.md) uses a different scarcity of balanced integral supports, and the [weighted symmetric transport partition](./project-zeros-symmetric-circle-transport-exact-partition-gluing.md) preserves a common coupling even where a local pairing fails. Here it is the paired square/non-square translate census that gives the minimum common integer refinement. No claim about a required step of the original Lean proof is made.
