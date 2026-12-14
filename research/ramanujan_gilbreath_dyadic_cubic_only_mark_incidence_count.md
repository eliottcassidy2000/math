# Cubic-only marks dominate the full dyadic cone

Fermat's [named-source visibility criterion](https://github.com/eliottcassidy2000/math/blob/223336c39ccc3cfa7e640de3268141a95d4615b2/research/fermat_gilbreath_cubic_only_gate_sharp_depth_actual_primes_20261214.md) gives the first possible depth for one mark. Here is the exact population count. Use every layer in the cone of depth N=2^s−1, and let the named unit source vary over every input site. Count a feasible gate separately for each source it can reach. A gate–source incidence is cubic-only mod 32 iff its prefix and suffix binomials are both divisible by four. This criterion and every count below are for frozen signs and an odd named half-source.

For s≥2 the number of cubic-only incidences is exactly
```
 C(N+3,3)
 − 2·3^s·(1+(s−1)/9)·(N+3)/3
 + 4^s·(1+(s−1)/4+(s−2)(s+1)/64).
```
The number of all feasible gate–source incidences is C(N+3,3)−(N+1). Thus the fraction of incidences first visible at degree three tends to one, with complement O(s·(3/4)^s). This is a count of *which marks can enter* somewhere on the frozen board, not a certificate size or fraction of actual prime boards. It concerns the full cone at dyadic depth, not the thinned dyadic bank whose bridge valuations are preserved.

## Borrow count

For a row length a, write u(a)=popcount(a), and t(a) for the number of 0→1 adjacent transitions on reading its s binary digits from low to high. There are 2^u(a) odd binomials on the row by Lucas. There are exactly t(a)·2^(u(a)−1) coefficients of valuation one: the single borrow must start at a zero digit and terminate at the next higher one, forcing the chosen low digit to be 1 and the next chosen digit to be 0; all other one digits are free. Let O(a)=2^u(a)(1+t(a)/2) count both cases. Then A(a)=a+1−O(a) is the number divisible by four.

For a fixed backward layer a, independently choose the prefix displacement j between 0 and a and the suffix displacement i−j between 0 and N−a. This gives exactly A(a)A(N−a) cubic-only incidences. Summing can include a=N, since A(0)=0. The plain product sums to C(N+3,3). To evaluate the cross term Σ (N−a+1)O(a), weighting words by 2^u(a) gives independent bit-one probability 2/3 and total weight 3^s. One 0→1 transition has probability 2/9. Conditioning on it changes E[N−a] by (2/3)2^j−(1/3)2^(j+1)=0. Hence the cross term is exactly 3^s(1+(s−1)/9)(N+3)/3.

Finally, N−a complements every bit of a. The product O(a)O(N−a) carries the constant multiplier 2^s. Under uniform bits the expected sum of upward and downward transitions is (s−1)/2. The expected product of the two transition counts is (s−2)(s+1)/16: an ordered adjacent pair of opposite transitions has probability 1/8, a disjoint pair has probability 1/16, and a position cannot have both. Expanding the two factors gives the last displayed term.

Exact replay by Kummer's digit formula gives (depth, cubic-only incidences) = (7,0), (15,8), (31,364), (63,6872), (127,93060), (255,1058368), (511,10834012). The density can grow to one without contradicting a small prescribed set of actual-prime signs or the [one-XOR lift over a situated lower chart](https://github.com/eliottcassidy2000/math/blob/28f3cdab15225905425736ff6e77d33400274c77/research/gilbreath_rule90_high_bit_over_fixed_lower_chart_20261214.md): that additional chart is not among the frozen low-order reads being counted here.
