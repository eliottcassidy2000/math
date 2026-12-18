# Sharp Hamilton-path periods for transitive modules modulo any integer

Replace a portal of a finite tournament by a k-vertex transitive module, keeping the outer incidences fixed, and let H(k) be its directed Hamilton-path count. Write the modulus as Q=2^e ∏p^f over odd primes, omitting 2^e if e=0. The sharp **universal** eventual period (least common period over all skeletons) is
```
lcm( P₂(e), { (p−1)p^(f−1) : p^f || Q, p odd } ),
P₂(0)=P₂(1)=P₂(2)=1, P₂(3)=2, P₂(e)=2^(e−3) for e≥4.
```
The sharp uniform starting index is the largest prime-power exponent in Q (k≥1 throughout). In odd characteristic the full unit-group period really occurs across the skeleton family; the dyadic saving is special. This does not claim one fixed skeleton attains the sharp universal composite period.

## Visit expansion and an isolating skeleton family

Use the [dyadic twin-module argument](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/rule30-twin-module-hamilton-sharp-dyadic-period.md): if A_j is the number of collapsed paths with j visits to the portal, then
```
H(k) = Σ_j A_j T_j(k),    T_j(k)=Σ_(i=0)^j (−1)^(j−i) binom(j,i) i^k .
```
Here T_j is the count of surjections onto the j ordered visits. Their interleaved excursions can be permuted, so (j−1)! divides A_j. The dyadic argument gives P₂(e); at e=1 the same expansion leaves odd powers congruent to 1 and even powers zero for k≥1. At odd p, every p-divisible base is zero mod p^f for k≥f; the other bases are units, giving the upper period (p−1)p^(f−1). The Chinese remainder theorem gives the composite upper bound.

For every r≥1 construct a skeleton with r−1 out-neighbors O_i and r−1 in-neighbors I_i of the portal. Let O_i→I_i and let every unmatched cross-edge point I_j→O_i. Orient the edges within the two groups in increasing label order. At most r visits are possible since each internal excursion needs at least two exterior vertices, first an out-neighbor and last an in-neighbor. With exactly r visits there is neither exterior prefix nor suffix, and every excursion must be one of the r−1 named matched pairs. Thus A_r=(r−1)! exactly; the excursions occur in any order. For r≤p this leading coefficient is invertible mod p^f. The r=1,…,p skeletons give a triangular system in the functions T_1,…,T_p. A second unit triangular system (the inclusion–exclusion formula above) converts these to the pure powers 1^k,…,p^k. Consequently every universal period, on any uniform tail, must also be a period for all these pure powers there.

## Why odd periods and starts are sharp

The residues 1,…,p−1 exhaust the units mod p, so their orders have lcm p−1 at the first prime level. For f≥2, the two bases 2 and p−2 (both in the family) cannot both satisfy x^(p−1)≡1 mod p²: expand the difference around −2, using the even exponent p−1; the first-order term is p(p−1)(−2)^(p−2), nonzero mod p². Thus at least one has p-adic principal order exactly p^(f−1) modulo p^f, by binomial lifting. This gives the full required lcm, including for a Wieferich prime of base 2. The pure power p^k also proves that k=f−1 cannot be included in a uniform periodic tail: its value there is nonzero, unlike every later value. For f=1 the allowed start 1 is already smallest. The sharp dyadic start and period use the two explicit small skeletons in the linked source. Reduction to each prime-power component forces all these divisibilities and start bounds for any universal composite period, so the lcm and the maximum exponent are sharp.

The [transitive tournament blow-up archive](https://github.com/eliottcassidy2000/math/blob/55afd043d7a3bd4d272d5a32a9a65f07681f1b58/01-canon/theorems/THM-3235-transitive-tournament-blowup-saddle-and-hypergeometric-decimation.md) supplies the blow-up viewpoint; keeping the portal visits named is essential here. A family of actual matched-pair tournaments realizes the triangular functions, rather than assuming algebraically independent visit coefficients. This does not advance a prime-density or Chan–Pak conjecture.
