# Exact fault budgets for signed ternary shell digits

Take m=3^k−1 with k≥1. A distinct physical query chooses one weight w and reads λ K_w(j;m) modulo 3, where the shell j is unknown and one unknown nonzero factor λ is shared by every read. Fix e arbitrary wrong reports and f flagged erasures and put r=2e+f+1. For recovering **even just the shell**, the sharp number of fixed queries is

    (k+1)r  if r≤2^(k−1);
    impossible even using all weights otherwise.

This extends the [calibrated digit decoder](https://github.com/eliottcassidy2000/math/blob/385e2cd017e9b4ba108a627ce12de9fb2bf0629b/research/krawtchouk-modular-adjacent-tests-and-carry-decoder.md) to an uncalibrated address with adversarial faults, in a restricted ternary family. The optimal bank also recovers λ. With known factor instead, remove the one calibration class: the exact number is kr, with the same feasibility cutoff. In particular, on 26 tile coordinates, one wrong read costs twelve fixed queries with unknown scale or nine with known scale. On eight coordinates the two-error-distance requirement of one wrong report is impossible, even reading the entire vector.

## The digit classes

Let a_i, b_i be the ternary digits of j and w, respectively. Because the base-three digits of m are all 2, those of m−j are 2−a_i. Over F_3, Frobenius expands the coefficient read as a product of one digit factor per i. There is no coefficient overlap, because every factor has degree exactly two in its own variable. The digit rows, indexed by a_i=0,1,2, are

    digit of weight     0     1     2
    a=0                 1    −1     1
    a=1                 1     0    −1
    a=2                 1     1     1

Call type ∅ the weights with no digit 1 and type i the weights with digit 1 exactly at i. Types i each have 2^(k−1) members; type ∅ has 2^k. These classes are disjoint and are actual individual coefficient queries, not pooled linear measurements. Choose r distinct queries from each type. Zero versus nonzero in type i reports whether a_i=1, so majority of nonerased reports recovers every digit's center flag. Now every factor for a weight digit 2 is known. Undo its sign wherever it appears. Type ∅ reports λ, and each type i then reports λ times the digit-1 column of the table. With r reports, ordinary majority corrects the faults at each step. If λ is already known, type ∅ is unnecessary.

To prove necessity for type i, take two shells whose other digits are all 1, and whose digits at i are 0 and 2. Keep λ the same. Their complete reports differ precisely on type i: no-1 types report the same sign and every other type containing a 1 is zero in both. With fewer than r reads of that type, the alternatives can be made identical by erasing up to f differing coordinates and allocating the remaining differing reports between the two possible fault explanations. For type ∅, take the *same pair of distinct shells* but opposite λ. Then only type ∅ differs. Thus its lower bound holds even if the decoder is never asked to report λ. The type-i cutoff follows from the number of distinct physical queries. This gives the complete characterization for any bank restricted to the union of these k+1 classes; it remains a necessary condition even if the bank also contains other types. It also gives the sharp condition with forbidden weights: at least r available weights in each required class, with no condition on other types.

The proof is the ternary analogue of the [archived marked sidecar](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/selfridge-undated-snapshot-raw-sidecar-cost.md) where every physical class carries its own necessary read. Here the reflected pair and the scale flip manufacture *different* classes, so calibration cannot be inferred from the named digits even when only the shell matters.

## A triangular tournament realization of the restricted observer

The unrestricted dimension 3^k−1 is never triangular (it is 2 mod 3). There is nevertheless a literal copy inside triangular dimensions m≡−3 (mod 3^(k+1)). Restrict addresses and queried weights to multiples of 3 from 0 through 3(3^k−1). Then digit 0 in both j and m−j is zero, their next k digits sum independently to 2, and the higher factors cannot contribute at the tested weights. The same table and sharp fault budget apply to this restricted bank. Triangular dimensions in that class exist because triangularity amounts to a square 8m+1; the congruence seeks a square root of −23 mod 3^(k+1). An invertible root mod 3 lifts by the elementary one-digit square-root update. Choose a positive odd representative u arbitrarily large and take m=(u²−1)/8. In particular m=78=binom(13,2) has digits 2220 in radix three, giving the 27-shell copy at tournament order 14. On that copy twelve fixed queries are sharp for one wrong read. This does not claim global optimality on the unrestricted 79-shell observer.

The shell-Walsh coefficients on these observers differ from Krawtchouk reads by binomial normalization. On the full m=3^k−1 family all those binomial coefficients are units mod 3, and on the triangular copy they are units on the specified weights and shells, by the digit binomial formula. Hence any address-dependent common binomial gain can be absorbed into λ without affecting address-only identification. The fixed-bank distances were exhaustively checked for k=1,…,4 and every feasible r≤4. This is a marked modular fault result, not a reconstruction of Gilbreath's leading prime column.
