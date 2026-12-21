# A mod-three mark improves the near-critical Collatz margin

**Proved as a sufficient condition, not a convergence theorem.** Tighten the reciprocal correction in the [readout-error product argument](https://github.com/eliottcassidy2000/math/blob/721f77b597adcfafbcc5e2adbaf2f7e91513a836/research/collatz-clock-readout-adversarial-prefix-errors.md). For a positive shortcut orbit with no repeat in its first T steps, let m count odd states among the T inputs. Let m_1,m_5 count odd states congruent to 1 and 5 modulo 6 among those inputs, omitting the very first odd input. With an absolute O(1),

```
log(x_T/x_0) ≤ m log 3 − T log 2
               + (log(m_1+1)+log(m_5+1))/18 + O(1)
             ≤ m log 3 − T log 2 + (log(T+1))/9 + O(1).
```

The coefficient 1/9 improves the 1/6 that results from counting all odd integers as possible states. An unbalanced distribution between the two mod-six shores can improve it further.

The exact product over shortcut steps is
```
log(x_T/x_0)=m log 3−T log 2 + Σ_{odd inputs x} log(1+1/(3x)).
```
After the first odd step, the orbit avoids multiples of three permanently: the odd update multiplies 3x+1 by the inverse of two modulo three, and any following halving also preserves being nonzero modulo three. The first odd input contributes at most log(4/3). The odd states in each of the two remaining residue classes are distinct. For a class r=1 or 5, the n smallest possible members are r,r+6,…,r+6(n−1), so their reciprocal sum is bounded by (log(n+1))/6+O(1). Apply log(1+u)≤u to get the displayed estimate.

Consequently if arbitrarily long prefixes of one positive orbit have
```
m ≤ T log_3 2 − (log(T+1))/(9 log 3) − ω(1),
```
the orbit repeats: otherwise the upper bound would force a positive integer below one. One can replace the logarithmic term by (log(m_1+1)+log(m_5+1))/(18 log 3) on those prefixes. This conclusion is repetition only, not identification of the cycle.

A second mark uses the same two residue shores. Between two consecutive odd states, let a≥1 be the exact halving count in the odd-to-odd update. Then 2^a y≡1 mod 3 for the successor y. Thus a is even if y≡1 mod 6 and odd if y≡5 mod 6. In particular each completed transition into shore one costs at least one additional halving beyond the one-halving baseline. All transitions into the m−1 odd inputs counted after the first are completed within the prefix, so T≥m−1+m_1. This is independent information which an odd/even clock alone does not record. Compare the [two-ended carry address](https://github.com/eliottcassidy2000/math/blob/423b60e8e906a93310f8b5bcf156c23aceffc922/research/shannon-principia-zero-trace-two-ended-address-pressure.md): in both cases a second marked residue constrains a bound missed by raw parity, without asserting that an arbitrary orbit satisfies the required frequency condition.
