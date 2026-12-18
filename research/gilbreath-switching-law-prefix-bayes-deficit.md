# Cap-three switching law: exact Bayes deficit after reading a finite prefix

This extends the [sharp single-cutoff test](https://github.com/eliottcassidy2000/abstract-structures/blob/6a796b43b61550e8377a512eaf07cde7342a7eb1/concepts/local-update-global-read/gilbreath-switching-law-sharp-cdf-discrepancy.md) using the [explicit density R](https://github.com/eliottcassidy2000/math/blob/c35cb578cd62b9ea63f2eefee9172098b2fca7bb/research/gilbreath-cap-three-density-relative-to-biased-bits.md). Write TV_m for total variation after observing m leading bits, and TV for total variation with the full address.

For a prefix w let S count its ones and A be the sum of contributions from zeros already seen. Conditionally under ν, R=A+2^(−S)R' for independent R' of the original density-value law. Define the integer state a=2^S(1−A). It starts at 1, moves a→a−1 on a zero, and a→2a on a one. The prefix likelihood decision compares a to 1 because E R'=1. This integer state is an exact sufficient decision state, without a hidden switch probability.

Define h(a)=Eν[(R−a)_+] at positive integers. For a≤0 the conditional full likelihood always favors μ, so these states can be killed. Let (Th)(a)=h(a−1)+h(2a) for a>0, with h=0 and all iterates zero at a≤0. Then
```
TV−TV_m = 3^(−m) (T^m h)(1).
```
Indeed the conditional difference of positive-part expectations is 2^(−S)[E(R'−a)_+−(1−a)_+], which is zero for a≤0 and equals 2^(−S)h(a) otherwise. Multiplying by the ν prefix probability 2^S/3^m cancels the data-dependent weight, so each surviving prefix takes exactly 3^(−m) of its terminal h. This gives the exact one-sided deficit. Also, for every finite p≥1,
```
||R−E(R | first m bits)||_p
  = [(1/3)+(2/3)2^(−p)]^(m/p) ||R−1||_p
```
under ν, by independence of S and R' in the centered conditional tail.

The full-address optimum is strictly better than every one-cutoff rule. As an explicit certificate, take the union of [0,2/3] and the disjoint cylinder 0.110000… (the six-bit prefix 110000, interval [3/4,49/64)). The first part gives discrepancy 3/8 by the sharp cutoff theorem. The cylinder contributes exactly 1/729: its S=2 and its four zeros give A=1, hence the excess comes only from the pending term 3^(−6). Therefore even two intervals improve on the one-cutoff optimum. This is about the synthetic cap-three laws, not a claim about actual prime gates.
