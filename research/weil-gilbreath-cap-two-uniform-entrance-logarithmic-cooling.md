# Uniform cap-two entrances cool at log₂(width), not 2 log₂(width)

In the constant-one moving strip choose the entrance cells independently and uniformly from {0,1,2}. Let T_n be the first time the width-n strip is binary. Then
```
T_n / log₂ n → 1 in probability.
```
The exact worst time is n, and [uniform sampling of distinct outputs](https://github.com/eliottcassidy2000/math/blob/5b6d0afe6e50daa3bc79c4eddc183cac3f961d23/research/riemann-gilbreath-cap-two-rare-hot-block-window.md) has its transition at 2 log₂ n. These are different sampling laws. The result here concerns random synthetic entrances, not prime gaps.

## The parity window seen by a uniform entrance

Use zero-based moving indices and p_j(s) for height parity. The entrance bits p_j(0) are independent Bernoulli(1/3). Conditional on all these bits, the initial hot bits in even positions are independent fair bits. By the [exact fiber theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/134e891a66a312a97f73868c4d955458431027a0/abstract-concepts/gilbreath-cap-two-sparse-clock-all-iterate-fibers.md), height 2 at time t is possible only at j≥t with the final parity window p_(j−t)(t),...,p_j(t) all zero. Moreover the eligible hot bits are independent fair bits conditional on the entrance parities. Thus it remains to count eligibility for the *biased* entrance parity law.

Take q the least power of two strictly exceeding t≥1 and write u_j=p_j(q). The within-time binary sweep multiplies the generating series by (1+z)^−1, with the boundary encoded as constant coefficient one and old slot j at power j+1. For q dyadic, (1+z)^q=1+z^q. Therefore u_j=p_j(0)+u_(j−q) in F₂, with a deterministic starting convention on each lane. Along the q residue lanes these are independent Markov chains which flip on each visit with probability 1/3. After L unrevealed visits, each lane bit has relative mass 1±3^(-L) compared with fair. Choose L=ceil(3 log(q+2)), so multiplying q such factors stays bounded above and below by absolute constants.

To determine the time-t window of t+1 slots ending at j, use the filter (1+z)^(q−t) on u. It uses the q+1 slots j−q,...,j, which contain every residue lane once and one lane twice consecutively. After the mixing run, the first q lane bits have a density bounded above and below by constants relative to fair. The one extra bit is a fresh flip with probabilities 1/3 and 2/3, so the same bounded-density statement holds on the entire q+1 inputs. The map to the t+1 window bits has full rank, because the filter has constant coefficient one and is triangular in the newest t+1 bits. Thus eligibility has probability between c·2^(-t) and C·2^(-t) for absolute constants, also conditionally on any entrance parity prefix ending at least (L+2)q slots before j. The early O(qL) locations satisfy the weaker uniform bound (2/3)^(t+1): condition on the entrance bits before j−t, and triangularity in the last t+1 independent entrance bits fixes one required bit word.

## Two sides of the threshold

If t≥(1+epsilon) log₂ n (rounded to an integer), a union bound for eligibility is O(qL(2/3)^(t+1)+n·2^(-t))=o(1) at the rounded threshold. No eligible location means no hot output.

If t≤(1−epsilon) log₂ n at the rounded threshold, take trial endpoints (L+2)q apart starting at that location. Reveal entrance parities sequentially up to each trial endpoint. Each new eligibility event has conditional probability at least c·2^(-t), regardless of the earlier revelations. Given all entrance parities, if K trials are eligible the probability none of these trial slots is hot is 2^(-K). Applying the conditional lower bound successively gives
```
E 2^(-K) ≤ (1−c·2^(-t)/2)^floor(n/((L+2)q)) = o(1).
```
Thus at least one height 2 survives below the threshold with high probability. The binary regime is absorbing, completing the result. No precise critical-window distribution is claimed here.

Atlas mechanisms: [exact versus partial traces](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/exact-vs-noisy-traces/archive-notes.md) distinguishes the law on outputs from the law on lifts; [shared witnesses](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/shared-witness-multiscale-probes/archive-notes.md) retains the joint zero window rather than one-point marginals; the [local/global update](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/local-update-global-read/archive-notes.md) converts the biased entrance law into independent lanes at dyadic time.
