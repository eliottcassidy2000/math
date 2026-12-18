# Feedback saves on the exclusive-companion Kummer menu

For the [exclusive-companion family](https://github.com/eliottcassidy2000/math/blob/380cb96461b09c0d16a6a7209186bfc994b47afc/research/littlewood-gilbreath-kummer-mixed-order-minimum-physical-reads.md), a fixed bank needs n(2t+f+1) physical reads with t wrong reports and f flagged erasures. If the order of the next read may depend on the previous reports, the exact worst-case cost for the *full marked exponent modulo L* falls to
```
(n+1)t+n+f.
```
Fresh distinct auxiliary primes are used throughout; there is no physical reread. The difference is that in feedback a certified report reveals exactly how many lies were spent on its track.

## Upper bound from spending the remaining lie budget

The noiseless construction picks one normalized character row for each exclusive order type, and the n values recover the marked exponent mod L. Install enough fresh copies of each row (up to known unit normalization). Process the row types one at a time. With R lies still possible, stay on the current row until one value has appeared R+1 times among its nonerased reports. This value is necessarily correct. If u_i other values were read there, exactly u_i lies have been spent. Subtract that count before moving on.

For n tracks, writing u_i for the lies spent on track i, the total nonerased count is
```
Σ_i [t−Σ_{j<i}u_j+1+u_i]
 = n(t+1)+Σ_i (i−n+1)u_i
 ≤ n(t+1)+t.
```
The last inequality uses u_i≥0 and Σu_i≤t. Erasures can add at most f. This upper bound works with full residue-valued reports, without assuming wrong replies are binary or that the marked parity is the only output.

## Exact adaptive lower bound

The exclusive menu is supported on {3,p_1,…,p_n}, with each p_i≡3 mod 4 and order i omitting only its own p_i among the companions. On the restricted inputs
```
(L/2) Σ_i z_i (e_3+e_(p_i)),  z_i∈{0,1},
```
the marked exponent determines the XOR of the n independent z_i. Every legal read of type i either is constant on this family or sees just z_i as two possible report values: the other toggles are invisible by the quadratic relation, and all odd components vanish. Give the algorithm even the stronger oracle that reads any designated bit z_i directly. Any lower bound for this oracle carries over (a constant real read can be simulated without an oracle call).

Erase the first f attempts. On the remaining attempts answer zero until n−1 coordinates have each received at least t+1 answers. The algorithm cannot stop earlier: as long as some coordinate has at most t zeros, both the all-zero input and the input obtained by flipping that coordinate are consistent with the transcript and have opposite XOR. At the indicated time the one remaining coordinate has at most t zeros. Keep answering zero on the completed coordinates; on the remaining one answer zero until it has t zeros, then answer one. It must receive at least t+1 ones before the two opposite-parity assignments can be distinguished: until then its t zeros are consistent with true one and its at most t ones with true zero. Hence at least (n−1)(t+1)+(2t+1) nonerased queries and f erased ones are forced. This matches the upper bound.

For three companion orders and one wrong report, feedback costs seven fresh reads instead of the fixed bank's nine. With one erasure and no lies, it costs four instead of six. This is an adaptive auxiliary report result for wheel phases, not a prime-run estimate.
