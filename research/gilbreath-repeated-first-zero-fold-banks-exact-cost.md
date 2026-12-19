# Repeated zero contacts have an exact two-fold, two-unit toll

This extends [Hardy's first-zero fold bank](https://github.com/eliottcassidy2000/math/blob/1de334dc7a8e6cba378f44f9938542017d81f277/research/hardy-gilbreath-optimal-first-zero-fold-banks-binary-partitions.md) in the local integer model. Every positive driver d gives x↦|x−d|, and every launch x=1,…,N uses the same ordered bank. Count contacts at distinct positive times; a hit does not stop the launch.

**Theorem.** To give every launch at least q zero contacts, the minimum total driver mass and minimum number of folds are
```
M_min = N+2(q−1),    T_min = ceil(log₂(N+1))+2(q−1).
```
They are attained together. All jointly optimal banks are exactly the jointly optimal first-zero banks followed by 2(q−1) unit drivers; hence their count is unchanged, and is given by Hardy's binary partitions. Equivalently, for ceilings M,T, the largest contiguous launch interval starting at 1 has length
```
max(0,min(M−2(q−1), 2^(T−2(q−1))−1))
```
when T≥2(q−1), and is zero otherwise. This includes the interpretation that the report of up to q−1 contacts may be lost, yet one genuine zero contact can still be certified. It does not treat erasure of a physical fold itself.

**Lower bounds.** No positive driver maps zero to zero. Every return to zero after a hit therefore takes at least two folds of total mass at least two. Launch N needs mass ≥N before its first hit, because while the running driver sum is <N it follows the subtracting branch. Every launch must hit once by time T−2(q−1); the binary inverse tree gives at most 2^(T−2(q−1))−1 distinct first-hit launches by that time.

**Construction.** In any mass-minimal first-zero bank, write S_i for remaining driver mass at step i. The suffix criterion is d_i≤1+S_(i+1). Track the whole interval of launches, now allowing zero as well. Whenever the entering heights lie in [0,1+S_i], the outgoing heights lie in [0,1+S_(i+1)], because max(d_i,1+S_i−d_i)≤1+S_(i+1). Consequently every launch is 0 or 1 at the end of the first bank. A unit driver swaps those two heights, and each pair of unit drivers gives each launch exactly one more zero contact. This realizes both lower bounds using any jointly optimal first-hit bank.

**Rigidity.** At total mass N+2(q−1), launch N must hit for the first time exactly after accumulated mass N. All remaining drivers are the minimum possible return budget: there must be exactly 2(q−1) of them and all equal one. Every other launch must have hit once before that suffix starts: with only 2(q−1) positive folds left, a launch with no prior hit could gain at most q−1 contacts. Thus the prefix is itself a first-hit bank of mass N; if the depth is also optimal, the prefix must have minimum first-hit depth. This proves classification.

**Phase versus synchronization.** At any fixed time the parity of a launch equals its original parity plus the parity of accumulated driver mass. For N≥2 full simultaneous zero is impossible, even though repeated first-hit certification is optimal. The two unit folds are a true period-two phase register. That distinction parallels the [Gilbreath first-arrival atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-cap-three-single-contact-dyadic-delay.md): identifying a hit does not identify its phase or its recovery time. Whether an actual consecutive-prime right frontier can realize an optimal prefix and this unit tail is a separate prime-realization question.
