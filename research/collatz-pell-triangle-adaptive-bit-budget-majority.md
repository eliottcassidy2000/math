# An exact adaptive majority bound for a three-candidate Pell payload

The [fixed triangle payload](https://github.com/eliottcassidy2000/abstract-structures/blob/486acd768034b6b7b93329fd8a1a4ed4a4c01258/abstract-concepts/odd-cycle-hamming-payload-sharp-fault-budget.md) follows three full folded reports, one of which may be wrong. The full replies can force a triangle of possible digits. The last observer has an injective raw address, so it can answer a bit predicate of that address; its own faults are charged independently. Allow feedback between these bit questions, not just feedback between the full reports and a fixed payload.

For three candidates with remaining lie allowances a,b,c>=0 and s flagged erasures in the last round, the exact adaptive count is
```
a+b+c+s+2.
```
For equal allowances t this is 3t+s+2. The exact fixed count is
```
a+b+c+ceil(3(s+1)/2).
```
So feedback saves floor(s/2) questions, **but saves none when the packet has only lies**. With one lie and two erasures, for example, the last round takes 7 adaptive bits instead of 8 fixed bits. These counts do not price the first three full reports.

## Adaptive lower bound, even with arbitrary binary questions

Spend all s erasures first. While three candidates remain, reply with the majority of their three truthful bits. Every such reply charges at most one lie across the three candidates. Suppose a candidate with original allowance c is first eliminated after r nonerased replies. It has spent c+1 lies, so the other two have jointly spent at most r−c−1. They retain combined allowance at least a+b+c+1−r. On two candidates any differing reply can charge either one; the adversary can spend their combined allowance before forcing a separation, so they require at least a+b+c+2−r further replies. This also handles queries that give identical bits, which spend no allowance. If the protocol never eliminates a candidate it cannot determine the answer.

## Matching adaptive upper bound

With no erasures, use a questions isolating candidate A, b isolating B, and c isolating C, then two additional questions isolating two different candidates. Every pair i,j differs in at least its two allowances plus one, so the answer word uniquely identifies the truth. Under erasures, simply advance the logical packet index on a nonerased reply and ask a fresh question for the same logical bit after an erasure. This assumes fresh physical slots may encode the same predicate on the surviving candidates. When distinct functions of the full residue are required, they can be padded on outside addresses without changing their answers on the candidates.

## Matching fixed upper and lower bound

Each pair i,j needs distance a_i+a_j+s+1. A bit cuts at most two of the three pairs, so summing gives the claimed lower bound. For the matching construction, give each candidate its own a_i singleton questions and distribute ceil(3(s+1)/2) additional singleton questions as evenly as possible among all three. Then every pair receives at least s+1 additional separating bits.

## Transfer back to the folded reports

For distinct reflected centers, two different digits agree on at most one of the first three whole replies, and the three vertices of a reflection triangle can all fit the transcript reporting its three edge values. On that transcript each has spent one *whole-report* error, but none has spent a *last-packet* bit error. Thus the symmetric triangle lower bound applies even if the packet asks arbitrary adaptive questions. On a general preceding transcript the known universal three-color packet from the fixed construction remains an upper bound without identifying a local triangle; continuing with all candidates explicitly, the triangle budget applies whenever the transcript has at most three candidates. In the folded bank a reply from each observer has at most two preimages, and any feasible candidate must appear in at least two of the three reported preimage sets. Hence there are at most floor(6/2)=3 feasible candidates. The last observer can answer any partition of these candidates because its raw read is injective on the marked cell.

Three archive comparisons: Moore-57 balanced half-fibers warn that a balanced aggregate does not locate the surviving candidates; variant-weighted blocker certificates motivate keeping separate residual allowances; half-neighborhood reflection distinguishes distinguishability of two rows from joint distinguishability. The majority proof is independent of those comparisons.
