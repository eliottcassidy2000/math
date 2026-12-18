# Sharp adaptive verification with errors and erasures for a single target

There is an exact adaptive theorem behind the [seven-singleton plus triangle Rule 30 certificate](rule30-unique-offgrid-repair-certificate-seven-plus-triangle.md). No dynamic program is needed for worst-case unreliable replies.

## General singleton-target theorem

Let a finite family of binary questions distinguish a single target from its rivals, and orient each answer so that the target answers 1. A query of the same question may be repeated and charged separately. For k≥1 let B(k) be the minimum size of a multiset of questions hitting the failure support of **every** rival at least k times, counted with multiplicity. Then, when testing whether an unknown object is the target:
```
fixed worst-case budget with t lies and e flagged erasures = B(2t+e+1);
adaptive worst-case budget with t lies and e flagged erasures = B(t+1)+t+e.
```
A flagged erasure consumes a query and returns no bit. The counts are upper bounds on how many reports may be wrong or erased across the entire test; the questions themselves are exactly identified. This is a target-versus-rivals verifier, not general decoding of all rivals.

**Fixed form.** Each rival's truthful answer word must be at Hamming distance at least 2t+e+1 from the target word. This is sufficient because erasing e coordinates leaves their distance above 2t, and necessary because one can erase part of their differing coordinates and split the remaining discrepancies between two budgets of t. Repetition naturally produces the multiset constraints.

**Adaptive upper bound.** Select an optimal B(t+1) multiset. At each planned question retry after a fail or an erasure until obtaining the intended pass. Reject as soon as more than t fails have arrived. Accept as soon as all planned passes have been collected (if the object is a rival, its support would have required at least t+1 false passes). Before termination at most t fails and e erasures have been retried, so the length is at most B(t+1)+t+e. If rejection occurs on the (t+1)-st fail, then at least one planned pass has not yet been collected, giving the same bound.

**Adaptive lower bound.** Follow the target's truthful all-pass branch through its first B(t+1)−1 questions. It cannot end sooner: some rival fails at most t of the questions issued, so the all-pass prefix is compatible with it using at most t lies. Fix such a rival after the prefix. For the next t questions answer as that rival; afterward erase the next e reports. At the resulting transcript length B(t+1)−1+t+e, both the target and the chosen rival are still consistent. The target has used at most t lies in the suffix, the rival at most t lies in the prefix, and both used the same e erasures. No decision tree can stop there. This also applies to a zero-error randomized strategy with a worst-case depth guarantee, by fixing its internal coins.

## Exact Rule 30 specialization

The checked family consists of 65,536 proposed insertion classes with one valid repair, 11,107. Within the twenty named phase-pair reports there are ten inequivalent predicates. Their minimal rival failure supports are seven singletons and all three edges on the remaining three vertices. Thus
```
B(k)=7k+ceil(3k/2)=ceil(17k/2).
```
The triangle contribution follows from the three pair-sum inequalities and is attained by trial counts floor(k/2), ceil(k/2), ceil(k/2). Consequently
```
adaptive(t,e) = ceil(17(t+1)/2)+t+e;
fixed(t,e)    = ceil(17(2t+e+1)/2).
```
With one lie the exact adaptive budget is **18**, versus **26** fixed if rereads are allowed. With one flagged erasure the adaptive budget is **10**, versus **17** fixed. The clean worst-case is nine. These figures describe verification of the *repair class*, not the 43-read phase bank or the exact adaptive two-lie phase recovery budget. Without physical repetitions, a different optimization applies; in particular the twenty original comparisons cannot support even one arbitrary wrong reply in a fixed bank, since each mandatory singleton has only two equivalent physical representatives there.
