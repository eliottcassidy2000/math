# A variable-length slope-one wheel reads physical-time moments without the lengths

Extend [the unequal-macro count](https://github.com/eliottcassidy2000/math/blob/05a092e77c645b19b5119076e127cc750797f2b4/research/collatz-ternary-break-counter-common-modulus-unequal-macros.md) and [the equal-length moment lift](https://github.com/eliottcassidy2000/math/blob/a896e00ec4e3ebce4686b8012f2f8ef88f393929/research/collatz-slope-one-wheel-lifts-to-ordered-moments.md). A single ending residue can give the **number of breaks and the sum of their physical reverse-time positions**, even when the completed macro lengths vary and are not supplied. It can give any fixed number of higher binomial moments too. The key is to choose the boundary receipt at the neutral affine fixed point modulo the read modulus, so the unknown elapsed neutral time disappears. This is a finite integer path construction, not an escaping orbit or a general decoder for arbitrary unmarked histories.

## Choose a neutral receipt rather than supplying elapsed time

Use the cited five-hop cores with integral carry numerators 601,1741,2881 and common slope lambda=243/2048. Write s=±1. The neutral core is U(x)=lambda x+s·601/2048; the other two add eps·s·1140/2048, for eps=1 or 2, to that intercept. Its rational fixed point is f=s·601/1805, since 2048−243=1805.

Choose ell coprime to 5·19, let b=2048^ell and Q=(2048^ell−243^ell)/1805. The integer Q is odd and prime to 3,5,19: at 5 and 19 the prime-power lifting formula gives v_p(2048^ell−243^ell)=v_p(1805)+v_p(ell). In particular f and the switch unit are defined modulo Q^(d+1). At the named beginning of the macro bank prescribe x≡f mod Q^(d+1). The dyadic parity guard is independent of this odd congruence and can be satisfied by CRT.

Macro i has an unreported length ell·r_i cores, for any r_i>=1. Its first core is a choice eps_i∈{0,1,2}; the rest are neutral. At the end y, subtract f and divide by the unit delta/lambda, where delta=s·1140/2048. This yields
```
Z = sum_i eps_i (lambda^ell)^(r_i+...+r_H)
  = sum_i eps_i (1 − 1805 Q/b)^t_i  (mod Q^(d+1)),
t_i = r_i+...+r_H.
```
Indeed the neutral component stays fixed modulo the read modulus regardless of the elapsed time, and a switch is then multiplied by one lambda per subsequent core. This weights a switch by its actual time counted backward in units of ell cores. It uses neither the individual lengths nor their sum as decoder inputs.

## Peel the moments, or suppress the unknown lengths entirely

For j=0,...,d, define M_j=sum_i eps_i binom(t_i,j). The Q-adic layers of Z give these moments by successive subtraction and exact division by Q. At layer j the leading unit is (−1805/b)^j. Given only an upper bound T on total macro time in units of ell cores, H<=T and M_j<=2T binom(T,j); choose Q larger than all these bounds. With fixed d the modulus has O_d(log(T+1)) bits; ell can be increased by a bounded number of steps to enforce the coprimality restriction. The total number of breaks is 2M_0, and the sum of weighted reverse-time positions is M_1. Forward positions are obtainable if total elapsed time is later supplied. In general these moments do not recover each length, position, or symbol. The same common growing head used in the earlier guarded constructions can pay for all finite packet contractions; only the named start of the bank is fixed by the neutral receipt.

There is also an explicitly length-*insensitive* version. If every r_i≡1 modulo Q^d, then (lambda^ell)^r_i≡lambda^ell modulo Q^(d+1). Hence t_i can be replaced by H−i+1 in the decoded moments, so the read gives **ordinal** positions independently of the unknown physical lengths, if the moment bound is chosen for ordinal rather than physical times. This congruence is sharp for making the neutral transfer of every macro uniformly identical as an affine map modulo Q^(d+1): at each p|Q, the unit-slope logarithmic lifting calculation gives v_p((lambda^ell)^u−1)=v_p(Q)+v_p(u), because p is odd and p does not divide 1805. Thus the slopes themselves agree with the one-period slope iff Q^d divides r_i−1. The fixed-point conjugacy then gives equality of the affine maps as well.

Archive moves: [exact finite overlap carries](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/witt-depth-collatz-branch-which-reads-detect-transport.md) suggest preserving the carry as a marked direction, [the signed CRT seam](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/fermat-bott-clock/mixed-signed-rail-affine-CRT.md) supplies the independent seed guards, and the [slope-one histogram](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/collatz-slope-one-histograms-and-binomial-moment-lifts.md) suggests lifting the unit slope rather than trying to reconstruct every length first.
