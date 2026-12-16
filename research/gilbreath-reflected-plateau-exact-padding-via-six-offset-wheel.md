# Prime spacings lower the reflected-shelf padding bound to 49

For the [height-14 reflected chart](https://github.com/eliottcassidy2000/math/blob/0617670cb2d0f8b8201b5cb376bd5be9ddc78c52/research/gilbreath-height-fourteen-reflected-primorial-shelf-obstruction.md), let L=t−6 be the long plateau's vertex count and let P_t be the product of odd primes at most L. Keep the previously computed least phase dilation λ. For all sufficiently large t the minimum positive admissible padding satisfies
```
P_t ≤ B_min ≤ 49 P_t.
```

Only primes in (L,L+12] remain after the plateau forces P_t|B and the small-wheel obstructions have been absorbed in λ. Any 12 consecutive integers contain four multiples of three, two of them odd. So at most four of the six odd positions can be prime once the interval is above 3.

For each prime in that window, use the prior sufficient test: normalize the plateau to 0,…,L−1 and require the residue L to remain absent. There are twelve outside vertices; each rules out at most one multiplier u in B=P_t u, 1≤u≤49, once t is large enough. Indeed a hit gives the linear equation
```
(L−a_i)P_t u ≡ λ g_i (mod p),
```
where a_i is the index relative to the plateau start and g_i is the nonzero unpadded partial-sum offset. If the coefficient is zero, the bounded nonzero right side is a unit for large p, so no u is excluded. Otherwise at most one of the 49 candidates is excluded, since p>49. At most 4×12=48 candidates fail, so one succeeds. It is a unit at every tested prime after the primorial cutoff.

## Exact padding test

For any particular u, each prime p in (L,L+12] only requires checking the twelve outside residues against the p−L missing plateau residues, rather than replaying the whole row. If p|B the raw tuple has at most twelve residues by the phase table and cannot cover p for large t. Otherwise normalize by 2B; the plateau fills 0,…,L−1, so failure occurs exactly when the twelve outside residues cover every remaining residue. This gives an exact bounded wheel for the least successful u, but does not claim the factor 49 is sharp or that an admissible tuple consists of consecutive primes.

The stronger [exact missing-residue intersection](https://github.com/eliottcassidy2000/math/blob/12d71a74a186def9a4c98790afa992250d997f23/research/gilbreath-reflected-primorial-padding-sharp-three.md) now lowers the bound from 49 to the sharp factor 3. This note records the simpler union-bound argument.
