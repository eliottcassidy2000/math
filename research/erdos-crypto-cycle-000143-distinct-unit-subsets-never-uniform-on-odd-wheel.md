# 000143 — enforcing distinct unit labels destroys every odd-prime uniform wheel

Cycle 210/223. Independent arithmetic. The previous results allowed repeated unit residues. Now require d DISTINCT physical labels from U(n), 0≤d≤φ(n). Let S_d(n,s) count d-subsets with sum s mod n.

The full uniformity classification is radically different:
* n=1,2: all feasible arities uniform;
* n=2^e, e≥2: exactly the odd arities uniform;
* ANY n containing an odd prime: NO feasible arity uniform.

Proof. At an odd prime conductor p, let m=φ(n)/(p−1). The character coefficient generating function is P_p(−z)^m=(1−z+z²−…+z^(p−1))^m. Therefore the Fourier coefficient at every primitive p character for arity d is exactly
(−1)^d C_{m,p}(d),
where C counts ordered m-tuples of digits from 0,...,p−1 summing to d. This is positive in magnitude for every 0≤d≤m(p−1), since every such d is representable. Therefore the full residue count cannot be uniform on the admissible parity support (which projects uniformly mod p). More explicitly, if T_0 counts subsets whose sum is zero mod p and T_a counts those with any fixed nonzero residue a mod p, then
T_0−T_a=(−1)^d C_{m,p}(d).
The zero column is favored at even arity, disfavored at odd arity, at EVERY odd prime conductor. This is far stronger than failure of count uniformity at just one large wheel.

For n=2^e,e≥2, at conductor4 the polynomial P_4(−z)^(φ(n)/2)=(1+z²)^(φ(n)/2) has coefficient binom(φ(n)/2,d/2)>0 at every even feasible d. Odd d kills all conductors h≥4 by h/rad(h)|d (the distinct-subset analogue of 136). Thus exactly odd d uniform; equivalently translation of the high digit subset is a bijection that changes its sum through a full cycle because d is odd. The small n case has one compatible residue.

## Examples and relation to physical prime labels
The exceptional cubic multiset wheels 15,24,30 and quintic inverse-totient-24 wheels do not survive imposing distinct residues. At n30, p3, m4, d3, the binomial digit coefficient of (1+x+x²)^4 at x³ is 16. Of the 56 actual distinct triples, T0=8 and T1=T2=24; contrast eight multiset columns at every odd target mod30. At n24 the same 3-conductor difference holds, and both are entirely distinct constraints despite equal φ=8. At a large p and m=1 the difference is ±1 for every d, precisely nonuniform even where the multiset count is perfectly uniform.

Actual primes may repeat residues despite being different integers. Thus this is a theorem about *wheel labels* not a claim that consecutive primes have distinct residues. It identifies one precise reason not to replace a finite prime-gap packing with a uniform multiset or distinct-set model indiscriminately.

Roots:
* [Erdős361 subset-sum shell p-adic precision](./erdos-361-subset-sum-shells-exact-p-adic-precision.md): a complete block of distinct integer labels can still repeat a residue, so preserve the distinction.
* [Prouhet signed seven wheel 28-board witness](./prouhet-signed-seven-wheel-28-board-witness.md): a carefully selected distinct subset can have a uniform directional count; it is not the whole unit power set.
* [Session44 coupled guarded moves](../05-knowledge/results/session44_guarded_native_moves_20261023/coupled-moves/check.py): agreement of integer incidence is stronger than aggregate mod8 agreement.
* Ramanujan's Hardy–Littlewood prime-color exact valuation is the peer contrast: one omitted color changes cyclic Fourier coefficients, despite unchanged total count.

No unconditional Andrica or Gilbreath proof is claimed.
