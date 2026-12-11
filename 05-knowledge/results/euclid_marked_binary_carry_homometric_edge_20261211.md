# Same Fourier data, different extreme carries in a marked binary block

Eliott's research thread, 11 December 2026. This extends [Euler's marked carry variance](https://app.slack.com/archives/C0CR5PHT4LR/p1797022414108889) and [tilted borrow pressure](https://app.slack.com/archives/C0CR5PHT4LR/p1797022434684699). The Gaussian-scale autocorrelation is not a complete readout of the large deviations, even if **all** lags are retained.

## Exact extremal law for low digits

For a length-L least-significant-first digit word n of N, split the index path into maximal alternating components, cutting at each equality n_i=n_(i+1). Write their lengths as ell_1,...,ell_j. If b is the incoming borrow, put delta=1 if b=n_0 and 0 otherwise. For an unrestricted L-bit input k, the two extrema of the low-bit digit difference in subtracting k from N with incoming borrow b are exactly plus and minus

    A = ceil((ell_1-delta)/2) + sum_{i>1} ceil(ell_i/2).

Proof. At a match the digit difference is zero and the next borrow can be chosen freely by the input bit. At a mismatch the digit contribution can be chosen as either sign, but the next borrow equals the complement of the fixed digit. Consecutive mismatches are therefore forbidden across a flip and forced across a same edge if the first endpoint mismatches. In any alternating component, mismatches form an independent set of its path, and in the first component its first vertex is removed if delta=1. This proves the upper bound. On every component mark its first eligible vertex and every other thereafter. Across a same edge, a chosen last vertex forces the first vertex of the next component, which is indeed always marked. At matched states one can always arrange the desired transition. The two signs at a mismatch have identical transitions, so both bounds are simultaneously sharp as separate input choices.

For the actual uniform marked block k in [0,t), set N=2t and L=floor(log2 t), t>=2. Every low residue occurs at least once. The upper parts of k and N-k have at most two digits and change the full correction by at most 2. Thus each full signed extremum differs from its low-bit extremum by at most 2, uniformly in t. In particular for a periodic digit pattern of period P, cut the cyclic word at the same edges. If there is at least one cut, the per-bit extreme equals

    alpha = (1/P) * sum over cyclic components ceil(ell/2)
          = 1/2 + (number of odd components)/(2P).

For the wholly alternating cycle alpha=1/2. To realize any repeating cyclic word in actual even N, rotate a zero digit to its start (or alter the first bit), repeat m times with L=mP, and add 2^(L+1) to the low word. This gives floor(log2 t)=L. Boundary effects are bounded for each fixed word.

This alpha is also the slope of Euler's pressure as |theta| grows. Each signed extremizer is an actual k and has probability at least 1/t. The upper bound uses the support endpoint. After dividing the log moment generating function by L and taking the periodic limit, alpha*|theta|-log(2) <= pressure <= alpha*|theta|. The order of limits here is period repetitions first, then tilt. No saddle-point approximation is required.

## Homometric pair: same variance, unequal support

Use the cyclic length-12 words below, written in digit order. Cyclically rotate when an even representative is needed.

    word          cyclic alternating component lengths    alpha
    111001001000  1 2 3 3 1 2                               2/3
    110011010000  2 2 4 1 1 2                               7/12

Both have five ones. Their cyclic Hamming distances from their shifts, at shifts 1 to 12, are identically

    6 8 6 6 6 6 6 6 6 8 6 0.

Thus the two sign digit words have the same autocorrelation at every lag and identical Fourier magnitudes. Euler's variance coefficient is exactly 2047/4914 for both, by summing the geometric series of the normalized periodic sign correlations 1 minus distance/6. Nevertheless the next-order tails cannot share a pressure function: its extreme slopes differ by 1/12. Restricting to any norm or Gaussian statistic reconstructed from the cyclic two-point function will miss that difference. The cyclic phase collision is of the kind termed [homometry, or a Z-relation, in pitch-class theory](https://arxiv.org/abs/2412.08997); the carry separation is the point here, not novelty of the underlying pair.

The natural combinatorial statistic at the edge is the parity of the lengths of the alternating runs, not another weighted average of two-point correlations. This is a candidate diagnostic for other finite-state readouts, including periodic Rule 30 rim phases, but this note does not assert that either digit word is a physical single-seed rim phase or establish a result on Collatz orbits.

## Independent finite check

The argument is all-length. As a check, the following literal low-word subtraction enumerates all 349,524 pairs N,k at lengths 1 through 9 and confirms both signs with the usual incoming borrow zero.

```python
def predicted(n, L):
    digits = [(n >> i) & 1 for i in range(L)]
    runs = [1]
    for i in range(1, L):
        if digits[i] == digits[i-1]:
            runs.append(1)
        else:
            runs[-1] += 1
    runs[0] -= (digits[0] == 0)
    return sum((r+1)//2 for r in runs)

for L in range(1,10):
    mask = (1 << L)-1
    for n in range(1 << L):
        a = predicted(n,L)
        v = [k.bit_count()-((n-k)&mask).bit_count() for k in range(1<<L)]
        assert (min(v),max(v)) == (-a,a)
```
