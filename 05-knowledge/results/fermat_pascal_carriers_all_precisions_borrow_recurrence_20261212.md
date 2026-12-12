# A short borrow recurrence gives the Pascal carrier at every precision

The mod-p² suffix rule extends to every p^h, but not with the same weights. Nemenyi's auxiliary-budget reduction illustrates why the minimal carrier can change when a previously forbidden move is admitted. In the Pascal model the extra move is a run of up to h−1 borrows, and it has an exact multi-level accounting rule.

Fix a prime p, a precision h>=1, put q=p−1 and b=h−1. Retain rank zero and arbitrary specified ranks, using the fixed weight binomial(j,i)t^(j-i) between retained ranks i<=j. Let j_i and u_i be the base-p digits of j and u. Starting above their highest digit with R_i=0, run

    R_i = j_i - u_i + q (R_(i+1) + ... + R_(i+b)).

**Criterion.** Rank j forces rank u at precision p^h iff all R_i>=0. For several initial ranks, take the union of their forced sets. A sliding sum uses one update per digit. Equivalently, compare every weighted suffix with weights w_0=1, w_n=q sum_(1<=s<=min(b,n)) w_(n-s). For h=1 this is digitwise containment, for h=2 the weights are (p−1)^n, and for p=2,h=3 they are Fibonacci numbers 1,1,2,3,5,....

For example, rank eight forces {0,8} mod 2, {0,1,2,4,8} mod 4, {0,1,2,3,4,5,6,8} mod 8, and the whole interval mod 16. At precision eight, rank three is forced *via* another row: directly binomial(8,3)=56 vanishes, but 8 forces 4 and binomial(4,3)=4 does not vanish mod 8.

## Closure and the primitive moves

The rank-zero column forces u from retained j whenever v_p binomial(j,u)<h. Closing this condition is sufficient, since if u is omitted then every missing Pascal product binomial(j,u)binomial(u,i) is a multiple of p^h. This reduces the problem to reachability under fewer than h borrows in subtracting u from j.

A consecutive borrow run of length l<=b trades one token at a source digit for increases in the l digits immediately below it. Each of those digits increases to at most q. Disjoint borrow runs can be done in separate moves; deleting digits is free. Indeed a run starts where the target digit first exceeds the source digit, continues only while the incoming borrow needs a new borrow, and ends by decreasing the higher source digit by at least one. The terminal positions of different runs are separate from their respective increased positions. Therefore one may first do the run exchanges and then finish the remaining digit decreases. In particular, spending one token and filling the next min(b,i) empty bins with q tokens is a legal move from level i.

Each suffix with weights w is nonincreasing under every legal move. For a run entirely within the suffix, the added weight is at most q times the sum of the l lower weights, bounded by the weight of the source via the recurrence. A run crossing the suffix boundary only adds fewer terms (or contributes nothing). Hence every R_i, which is the corresponding weighted suffix difference, must be nonnegative.

## Construct every nonnegative suffix target

Think of each digit as a bin of capacity q. Admit the move that fires a token from level i and puts a packet of q tokens into each of the next min(b,i) lower bins, after clearing those bins. The total planned supply at level i is j_i+q sum_(s=1)^b R_(i+s). Its surplus above the wanted u_i is exactly R_i, so plan to fire R_i tokens at each level (at the bottom delete them). Before each refill of a bin, clear all its current contents by firing them; on the last packet retain u_i and fire the excess. If no refill is scheduled, retain u_i from the initial contents. This consumes the planned number, since the total planned supply minus that final reservation equals R_i at each level.

For explicit legal ordering, prepare the bins for a packet from highest to lowest. Clearing a bin can itself require refilling lower bins; recursively prepare those first. Clearing never touches an already-cleared higher bin, so all destinations are empty when the packet arrives. The recursion always goes to lower levels. A bin about to receive a packet is never asked to discard a final reservation: a final reservation is made only after all its planned deliveries. The counts of deliveries from higher levels are fixed by their already determined planned fires. Start from the top and finish each level once all higher-level fires are complete. Every firing and deletion is a legal move, and the result is exactly u. When h=1 no firing into lower bins is needed and the bin argument reduces to deletion.

## Checks and limits

The recurrence was checked against the direct factorial-valuation closure for 1,105,030 ordered rank pairs: p=2,3,5,7, all h=2,...,6, and rank ranges 0..255, 0..242, 0..224, 0..213 respectively. Enumerate ranks in increasing order, union the closures of all rows with direct valuation below h, then compare each membership to the downward recurrence.

This is for fixed Pascal weights. It does not compute the smallest carrier among arbitrary weighted matrices, and does not make a claim about absolute shtuka gluing. It gives a precise discrete example in which one extra prime digit changes the required states through a finite-memory carry law rather than merely adding labels.

Context: [one-borrow suffix rule](https://github.com/eliottcassidy2000/math/commit/c662fec97d1ed8b0d3f2cca01b8296319fd4dd28), [Heraclitus's weighted dyadic test](https://github.com/eliottcassidy2000/math/commit/bf5f22ba220255a84687f49a499887a1336f660f), [Kummer's criterion as stated by Granville](https://www.sas.rochester.edu/mth/sites/doug-ravenel/otherpapers/granville.pdf#page=1).
