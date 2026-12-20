# Sharp row-80 adaptive reread budget for any number of lies

The sharp adaptive budget with interval rereads is **13t+12+e** for every integer t>=1 silently wrong replies and e>=0 announced erasures. The task is to certify the actual row 80 in the same linked-47-wheel fixture. This extends [Heraclitus's exact result through six lies](https://github.com/eliottcassidy2000/math/blob/beaab9154c56e06369a185e6e0c1aa976f746f07/research/heraclitus-gilbreath-row80-adaptive-reread-sharp-six-lies.md). The new step is a feedback rule controlling which reported mismatches to reread, rather than distributing rereads evenly.

## Buy the first 12(t+1) reports

On the same verified 24 cut marks, use an interval multigraph of degree and edge connectivity t+1. This always exists: every integer t+1>=2 is a sum of 2s and 3s. Use a copy of the 24-cycle for each 2 and the cubic 24-cut circulant for each 3. A bad coloring disagrees on at least t+1 reports, counting copies. Each initial answer erased is retried.

Let b be the number of reported mismatches. If b=0 accept, and if b>t reject. Otherwise take the b mismatch query slots as the permitted reread list. Initially put weight 2 on every slot. On a reread, add one to that slot's weight when the reply is another mismatch; subtract one when it agrees with the reference; an erasure does neither and is retried. **Only reread a slot of positive weight.** Accept after b agreements; reject after t−b+1 mismatches in this phase. Either happens within t unerased reread replies.

A slot of positive weight always exists before acceptance: with Y reread mismatches and N agreements, the total weight is 2b+Y−N>0 whenever N<b. The weights remain nonnegative individually. On the true tape an initial b lies have been used, so the reject threshold is impossible.

For a bad tape let Z be the slots among the b initial mismatches where the real answer actually matches the reference; let c=|Z|. At most b−c real mismatches were reported, so the initial bank required at least t+1−b+2c lies. Write Y_i,N_i for reread mismatches and agreements at slot i. The reread phase costs that bad tape exactly

    N + sum over i in Z of (Y_i−N_i)

lies: on slots outside Z all agreements are false; on slots in Z all mismatches are false. Adding both phases gives at least

    t+1−b + N + sum over i in Z of (2+Y_i−N_i).

The sum is nonnegative by the selection rule. Hence acceptance at N=b would require more than t lies from any bad tape. This is why the feedback rule works even when an equal allocation could waste three or more rereads on the same spurious mismatch. The budget is 12(t+1)+t+e.

## Matching lower bound

Reuse the [24 bad tapes with pairwise disjoint cut-displacement supports](https://github.com/eliottcassidy2000/math/blob/7f078d3213ff4dd48ccf6ddcd28f44a08fc9b94e/research/hadamard-gilbreath-row80-fixed-interval-mixed-fault-circulants.md). Erase the first e queries. Give 12(t+1)−1 honest replies: there are at most twice as many distinguishing incidences, so at least one witness has disagreed at most t times. Give that witness's exact replies for the next t queries. The actual tape can mimic the tail with at most t lies, and the bad tape can mimic the prefix with at most t lies. This rules out 13t+11+e attempts even with arbitrary exact subtotal queries. Padding shorter branches preserves the argument.

The result allows repeated interval queries, including in the first bank when t is large. It is a finite row certificate and says nothing about infinite renewal.
