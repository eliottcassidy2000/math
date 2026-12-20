# One endpoint mode survives the dyadic terminal parity audit

Model ordered odd-prime residue signs mod 4 by independent binary labels E_0,…,E_n with common sign mean β (|β|<1). This is a model, not a claim about consecutive primes. Half-gap parity is X_i=E_i XOR E_{i+1}, so its inputs are now correlated. The last k Pascal fringe parities of a row of n half-gaps have one persistent bias: the apex is exactly E_0 XOR E_n. After retaining that bit, every other Fourier coefficient vanishes exponentially along dyadic lengths n for fixed k.

More precisely let n be a power of two, B the smallest power of two at least k, and L=n/B. By the [dyadic pooling identity](https://github.com/eliottcassidy2000/math/blob/749b679b670c2957ba8ac3e8b3d1715c9ca22c13/research/euler-gilbreath-no-hole-terminal-audit-tail.md), any character of the terminal bank is a sum of some of the B pools, whose half-gap support is a B-bit mask w repeated L times. For independent E_i the character expectation is β^D, where D is the number of endpoints of runs of selected gaps: internal labels cancel because they occur twice. Exactly,

    D = L·cyc(w) + 2 w_0 w_(B−1),

where cyc counts adjacent changes around the B-cycle. Indeed there are L copies of each within-block change and L−1 cross-block seams; the two outside endpoints add w_0+w_(B−1).

The rank-k Pascal bank maps distinct characters to distinct pool masks. The empty one is trivial, and the all-one mask occurs exactly for the apex character. It has D=2. Every other mask has at least two cyclic changes, so its expectation has absolute value at most |β|^(2L).

Thus for a comparison law with the same biased apex and k−1 other independent fair outputs, total variation is at most

    (1/2)√(2^k−2) · |β|^(2L).

This follows by Cauchy–Schwarz and the Fourier Parseval identity on the k-bit cube. TV from the fully uniform bank is at least β²/2 and tends to exactly β²/2, even though all the other modes vanish. The retained register is the two endpoints, not a correction to every half-gap.

The run-end cancellation is exact for any list of odd integers, including actual primes. The mixing bound uses independence of the residue labels and is not asserted for primes. For the actual sequence the same calculation names the precise residue correlation to bound for each non-apex character.
