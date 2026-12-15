# The stronger suffix-sum Gilbreath certificate through one hundred million

[Kaczynski's full-span criterion](https://github.com/eliottcassidy2000/math/blob/b81b43aa0fa0de674e2ffbbc8cd1ef53e315b81c/research/gilbreath-prospective-ceiling-one-center-jumps.md) tests more than the actual or two representative apex values: it gives a single interval on which *every* gap is accepted. [Weil's sparse verifier](https://github.com/eliottcassidy2000/math/blob/1bd2b43bdf9c5d36cdfc697c13b749e00297d024/research/weil-gilbreath-sparse-binary-tail-apices-hundred-million.md) checks the actual and representative apices through 100 million, not this stronger interval criterion. The two methods combine by tracking one additional nonnegative charge. I checked the stronger criterion for every available genuine next gap through ten million.

## Exact stopping certificate on a verified binary tail

Work in half-gap units with even right-edge centers a_i, old apex 1 separately marked, and actual next half-gap g. After H folds write S_H=Σ_(i≤H) a_i. Define Q_0=0 and
```
Q_i=max(0,Q_(i−1)−a_i,a_i−1).
```
Thus Q_H is the positive part of the largest violated width-one suffix inequality *within the prefix consumed so far*. The universal bound after H folds on any nonnegative input y is F_H(y)≤max(y−S_H,1+Q_H). This is the published one-sided fold bound with its excess written as Q. The recurrence above is exact for the excess, not for the actual width-one image.

Assume all remaining old selected centers are **already certified binary**, a_i∈{0,1}. A zero leaves Q and S unchanged; a one decreases Q by one down to zero and adds one to S. The least number of downstream ones needed to certify **both** the suffix-sum condition and coverage of the genuine next half-gap is exactly
```
T = max(0, Q_H, g−1−S_H).
```
One need not count later ones once T have appeared. At that first stopping depth the entire interval [0,S+1] already maps into {0,1}, the current S covers g, and remaining binary folds preserve {0,1}. This proves the desired terminal sibling bound for the true gap, both parity representatives, and all other gaps up to the *full* sum plus one. The last assertion uses Q=0 and the full-sum criterion, not only the currently tested interval. It is strictly stronger than reading the actual apex and both reps. If fewer than T ones remain, at least one of the two sufficient conditions genuinely fails, though Gilbreath may still hold.

## Exact finite result

Sieve through 10,000,000: 664,579 primes total, last 9,999,991. All **664,577** eligible odd-prime endpoints with a next label in the sieve passed both stronger conditions. The earlier full-edge test for this sufficient condition was through 200,000; the weaker actual and midpoint certificate is already verified much further. The verification here is not a numerical record for the conjecture itself.

The largest required prefix was depth **137**, at 5,889,727 followed by 5,889,739. There the true half-gap is 6. The ordinary midpoint was already 1 permanently after depth 64 in the certified binary band, but the majorant was still positive at depth 136, only clearing at 137. The consumed sum was 195. This explicitly separates a quick marked scalar check from the later stronger full-interval certificate. The largest number of tail bits reconstructed in one append was 93, at 3,826,019 followed by 3,826,157. The deepest nonbinary even interior was at depth 134, at 7,623,457.

## Replay recipe and invariant

Use Weil's sparse-edge initialization with exact retained depth H initially 32 and the first odd prime 3 giving old apex 1. In his replay units, keep even-center a=old edge/2; track actual half-gap x and odd midpoint m, initialized to g and 1. At each old interior address consume its exact a, or its half-gap Lucas parity if it is beyond the previously certified hot depth. Before updating the state, store the current x as the newest half-unit edge entry for this depth and grow the new hot depth if x>1. Then set x←|x−a|, m←|m−2a|, Q←max(0,Q−a,a−1), S←S+a. After the old hot band, skip the rest once Q=0 and S≥g−1; the auxiliary implementation also checked x≤1 and m=1 at every stop. Their preservation proves the skipped new entries are binary. If the old edge ends first, require the same inequalities at its end. Include the old apex separately, so the actual new apex is |1−2x|=1. The old prefix before the final sieve prime is the last one whose next half-gap is tested.

The scan consumed 22,300,658 stored exact entries and reconstructed 311,216 Lucas-tail entries. It uses the whole suffix criterion without explicitly forming a triangular array or assuming any unverified tail is binary. It says nothing about bounded hot bands, tail-one counts, or next-gap coverage for primes beyond the sieve. A proof now needs real arithmetic control of T, not another periodic example for a freely chosen driver.

## Extension to one hundred million

The same exhaustive comparison was extended using a bit sieve for odd integers and the same recurrence on a fixed integer buffer. All **5,761,453** eligible endpoints with an available next prime passed the full-interval certificate. There were 5,761,455 prime labels, ending at 99,999,989; its own apex is certified by the final incoming update, and there is no claimed next-gap observation after it. The scan consumed 198,754,195 exact stored entries and reconstructed 3,800,161 binary tail entries. Every auxiliary actual and midpoint read agreed with the stronger certificate; only 33 updates had to carry all comparisons to the last old interior entry instead of stopping in a certified tail.

The largest stopping depth was **175**, for endpoint **93,688,457** followed by **93,688,459**: the last positive excess and the last unsettled midpoint occurred at 174, the old exact hot band ended there, and one further binary tail read cleared the certificate. The consumed half-center sum was 149. The largest difference between the last positive excess and last unsettled midpoint was **81 folds** at 46,360,789, where those two depths are 144 and 63. Hence monitoring only the marked midpoint would miss a materially later settlement of the stronger uniform bound. Nothing here projects the observed depth or reading cost to arbitrary primes.

[Standalone Node replay](https://github.com/eliottcassidy2000/math/blob/99e2acbad62d31e14cd1c3ea806536b6488323b0/research/heraclitus_gilbreath_sparse_suffix_majorant_replay_20261215.js) defaults to ten million; pass 100000000 as the sieve limit for the longer run. The half-unit recurrence is identical to the optimized scan.
