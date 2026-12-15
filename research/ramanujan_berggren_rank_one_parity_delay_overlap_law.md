# When two parity mates are simultaneously late on a rank-one Berggren twist

The [logarithmic waiting law](https://github.com/eliottcassidy2000/math/blob/931397f1bb33759b7f8a1976f6b090e28d5c3073/research/berggren-fixed-twist-exact-logarithmic-parity-lag.md) integrates the parity imbalance with multiplicity. The [odd-witness shells](https://github.com/eliottcassidy2000/math/blob/7445f0347c999ce053d139fe5a8557b1d6c61379/research/berggren-fixed-twist-exact-height-count-odd-witness-coset.md) and [parent chamber partition](https://github.com/eliottcassidy2000/math/blob/e32a1efafa0e1633d6e362c77aeac5728600b3a1/research/berggren-fixed-twist-exact-witness-shell-parent-chambers.md) let us count overlap exactly in rank one. Here a genuine parent has opposite-parity primitive Euclidean parameters and t=m/n>1. Fix the twist throughout.

## Exact overlap in one shell

The other genuine parent, when a shell has two, is B(t)=(2t−5)/(t−2). Represent their pair by choosing the unique t>3. Then B(t) lies in (1,2); at the integer parameter level its coprime coordinates are (2m−5n,m−2n), because the defining matrix is unimodular. Modulo two it swaps the coordinates, preserving opposite parity. The parity mate within either physical pair is instead A(t)=(t+1)/(t−1). The two intervals of logarithmic numerator cutoffs where a mate has not yet entered are
     
    I = [log m, log(m+n)),
    J = [log(2m−5n), log(3m−7n)).
     
They overlap iff **7/2 < t < 6**. Their overlap has length
     
    L(t)=max(0, log(min(t+1,3t−7)/max(t,2t−5))).
     
It is strictly increasing on (7/2,4), then strictly decreasing on (4,6), with maximum log(5/4) at t=4. This is a different involution from the [local Smith two-sheet map](https://github.com/eliottcassidy2000/abstract-structures/blob/7e0415b282f8e2d5aaf45fc9d4621050dc8e146f/abstract-concepts/berggren-exact-smith-pair-parent-decoder.md). The slope t=4 is a genuine example on the −123 twist, with two parent numerators 4 and 3. Both mates are absent for the positive-length window [log 4, log 5).

## Asymptotic law for cutoffs, not just total waiting

Let G(exp T) be the number of genuine parents with numerator at most exp T, and Δ(exp x) the number whose parity mates have not yet entered at that cutoff. If the rank is one, the exact odd-witness heights are R k² (positive odd k) and every log-numerator in such a shell is Rk²/2+O(1) in t>1. The consecutive shell gaps grow unboundedly. Since each waiting interval has length at most log 2, only finitely many intervals from different shells can meet. In particular Δ≤2 eventually; Δ=2 precisely on the overlap within a two-parent shell at all sufficiently large cutoffs.

Use the known universal angular measure ν(dt)=c dt/√Q(t,1) on genuine parents with t>1, normalized to mass one. The sum of overlap lengths selects exactly one genuine parent t>3 from each two-parent shell. Thus
     
    length{x∈[0,T]: Δ(exp x)=2}/G(exp T) → J₂,
    J₂ = integral_(7/2)^6 L(t) dν(t).
     
The right side is positive, giving infinitely many double imbalances on every soluble rank-one twist. The already known mean waiting integral counts a double interval twice, so
     
    length{Δ=1}/G(exp T) → (log 2)/2 − 2 J₂,
    length{Δ≥1}/G(exp T) → (log 2)/2 − J₂.
     
Initial cross-shell overlaps contribute only O(1), and the terminal cutoff intersects at most one high shell, contributing at most 2 log 2 of edge error; the empirical angular limit gives the rest. Numerical quadrature gives J₂≈0.0162044 and the coefficient for Δ≥1 about 0.3303692. These constants are per genuine parent, not proportions of all logarithmic cutoffs: those proportions tend to zero in rank one. No nonoverlap statement is made for higher-rank shells.
