# Counting linear caps for the two-ramp Gilbreath chart

For the [two-ramp chart and exact wheel](https://github.com/eliottcassidy2000/math/blob/4f36103188faece6a839847d4ea1e55b88159335/research/weil-gilbreath-triangular-ramps-linear-cap-and-exact-wheel.md), let n=2^(s+1)−1 grow and count admissible integer caps H in [n,λn] with λ>1 fixed. For 1<λ≤13/12 the count is
```
(297/800)(λ−1) n/log n + o(n/log n).
```
The two allowed multiplier types in this range, 12H−5 prime and (12H−5)/5 prime with 5 dividing 12H−5, account for limiting fractions 5/9 and 4/9. This counts admissible offsets, not consecutive-prime runs. The [fixed-depth natural density](https://github.com/eliottcassidy2000/math/blob/58fbc0405b09702beba71c96b8d318f67866f0eb/research/shannon-gilbreath-ramp-admissible-cap-density-local-table.md) takes an unbounded cap range *before* letting depth grow; it is a different limit.

## Finite multipliers and their prime progressions

Set F=12H−5. Its residue is 3 modulo 4. The exact small-prime table excludes divisibility of F by 3, 7 and 11 (for 7 and 11 the forbidden H residues are 1 and 5). The large-prime part excludes every remaining prime 3 mod 4 through n. Therefore at least one prime P>n, P≡3 mod 4, divides F. For n>12λ there cannot be two such prime factors, even with multiplicity. In F=mP, all prime factors of m are 1 mod 4, and m<12λ. Conversely these facts plus the five small residue checks are sufficient by the exact wheel, so there is no inclusion–exclusion over multipliers.

For each m count P in its corresponding interval in the fixed modulus 180180=36·5·7·11·13. At 36, exactly two of 12 unit residues let H be integral and H mod 3 lie in {0,2}. For q=7,11, respectively 3 of 6 and 9 of 10 unit classes pass. For q=5 the weight is 1/4 if 5 does not divide m and 1 if it does; for q=13 the weight is 11/12 if 13 does not divide m and 1 if it does. Indeed if q does not divide m one must discard any allowed H with 12H−5=0 mod q, since P is a unit. If q divides m, H is pinned to that residue and it passes at both 5 and 13. Thus write
```
w(m) = (11/640) · 4^[5|m] · (12/11)^[13|m].
```
By the [fixed-progression prime number theorem](https://arxiv.org/abs/1802.00085), the general leading coefficient of n/log n is the continuous piecewise linear function
```
Σ_m w(m) · [12λ/m − max(1,12/m)]_+ ,
```
over m whose prime factors are all 1 mod 4 (including m=1). There are only finitely many positive terms on any bounded λ interval. A multiplier m≥13 enters at λ=m/12; m=13 itself contributes zero at the endpoint 13/12. Thus below that point the sum is just 12(λ−1)(11/640 + (11/160)/5), yielding the stated coefficient and proportions.

An exact unit-class scan of the modulus gives 594, 2376, 648 admissible classes for multipliers 1, 5, 13 respectively, out of 34560 units. For n=262143 and λ=25/24, direct sieve counts give 161 caps of type 1 and 145 of type 5. These finite counts are an arithmetic check, not the limiting ratios. The structural move is the same order of operations as in the project's [named prime wheel](https://github.com/eliottcassidy2000/math/blob/0efe1370c095259a69cad966dd1493d540bbc1f0/research/lagrange-gilbreath-primorial-nested-dyadic-ramps.md): impose the marked obstruction before averaging, here by reading the unique large prime.
