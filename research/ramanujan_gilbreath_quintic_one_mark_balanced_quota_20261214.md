# One quintic mark per prime with exact half quotas and a sharp product

**Proved, finite lookahead only.** The [one-mark greedy tracker](https://github.com/eliottcassidy2000/abstract-structures/blob/9d2575b0fb18fd5f2c8f4ff66afd70fb1f1b3941/abstract-concepts/quintic-wheel-one-mark-greedy-sharp-product.md) controls the log product but does not constrain how many ordinary versus conjugate factors it retains. The two tasks can be met simultaneously. In every even-sized dyadic prime block we can retain exactly half of each type, with bounded imbalance in **every prefix**, while still approaching any prescribed log multiplier b within O(X^(−1/2)).

Let x_p=a_p/(p+1), h_p=atanh(x_p). The corrected ordinary and conjugate factors from the [marked triple counts](https://github.com/eliottcassidy2000/math/blob/e601c6d330fb6fc21438eae0650a4529180c1df4/research/gilbreath-quintic-conjugate-triples-and-trace-balanced-wheel-product.md) are 1±x_p. Their geometric mean is sqrt(1−x_p²), so the log ratio of a selected product to the geometric mean is S(X)=Σ_(p≤X) eps_p h_p, eps_p∈{±1}.

## A two-register prefix rounding lemma

For m even, real h_i and fractional signs f_i∈[−1,1] with Σf_i=0, there are integral signs eps_i with Σeps_i=0 and, for every prefix J,
```
|Σ_(i≤J)(eps_i−f_i)| ≤ 4,
|Σ_(i≤J)(eps_i−f_i) h_i| ≤ 4 max_i |h_i|.
```
Read the current f_i in order. Leave earlier boundary values ±1 fixed. Whenever three unsettled coordinates accumulate, take a nonzero direction on those coordinates orthogonal to (1,1,1) and to their three h values, and move until a coordinate reaches ±1. The two weighted prefix sums are unchanged at the current checkpoint. At most two old coordinates can ever change after a checkpoint; each changes by at most 2, proving both error bounds. At the end, round the remaining at most two coordinates with their exact residual unweighted sum. The target sum is an integer of the same parity as the number of remaining positions because m is even, and is in the feasible interval, so it can be attained. This finishing move is still within the same checkpoint error bounds.

## Track the missing log with no fractional over-quota

Use the good primes p>5 in dyadic blocks, taking each prefix ending at 2^j back by one prime if necessary so its count is even. This changes at most one index at each boundary. Let block scale X=2^j and H=max |h_p| there. Hasse gives H=O(X^(−1/2)).

In each sufficiently large block there are ≫ X/log X primes on **each** side h_p≥c/√X and h_p≤−c/√X, for one fixed c>0. This follows from the [Sato–Tate theorem for non-CM forms](https://ems.press/journals/prims/articles/4468) and the prime number theorem, applied to fixed positive and negative subintervals for a_p/(2√p). The Bring quotient has nonintegral rational j=−25/2 and therefore is not CM. Dropping one boundary prime does not change the conclusion.

Pair equal numbers N of these positive and negative occurrences (the pairing need not be by neighboring positions). Write L=Σ_pairs(h_+−h_−), so L≫√X/log X. If the remaining desired log R=b−S at block start satisfies |R|≤L, assign +lambda to each chosen positive trace and −lambda to its paired negative trace, with lambda=R/L; all other fractional signs are zero. This keeps the total count zero and provides exactly the desired log R at the end. Even if one sign group occurs entirely first, all nonzero signed log contributions have the sign of R, so every fractional prefix lies between 0 and R. Its count magnitude is at most N|lambda|≤sqrt(X)|R|/(2c).

Round by the lemma. If |R|>L, which can happen at the beginning, use all fractional signs zero for that block. The block errors are summable because Σ H over dyadic scales is finite. Whether we compensate or skip, the remaining residual is uniformly bounded: a skip adds at most 4H in magnitude, and a compensation sends the residual to at most 4H. Since L tends to infinity, after finitely many blocks every residual is feasible. From then on |R|=O(X^(−1/2)) by the preceding block's final error. It follows at **all prime cutoffs inside the block**, not just its endpoints, that S(X)=b+O(X^(−1/2)) and the integer sign imbalance is O(1). Every whole block has exact count zero. The constants may absorb the finitely many initial blocks.

Finally [the sharp conjugate-pair product](https://github.com/eliottcassidy2000/math/blob/e601c6d330fb6fc21438eae0650a4529180c1df4/research/gilbreath-quintic-conjugate-triples-and-trace-balanced-wheel-product.md) gives (log X)∏(1−x_p²)→C0>0, hence the quota-constrained one-mark product satisfies
```
sqrt(log X) · product_(5<p≤X)(1+eps_p x_p) → exp(b) sqrt(C0)
```
unconditionally. The controller uses signed traces and can look ahead within the current dyadic block. It is not a claim about an all-online fair controller, a fixed global quadratic twist, or the unmarked central Euler product.

**Replay.** Computed exact traces for 1,226 primes through 9,973 and used numerical log rounding at target zero. Every completed even block had exact zero sign imbalance; the largest absolute prefix imbalance in this run was 4. A separate numerical replay checked 202,692 prefix bounds in 2,048 mixed-length synthetic blocks. The deterministic proof does not use this numerical approximation.
