# The whole synchronous sevenfold bank collapses to one source

For the [classified sevenfold paired profiles](https://github.com/eliottcassidy2000/math/blob/1e32276d102f6d3c619e12a5200fd6422970de00/research/chan-pak-sevenfold-all-companion-profile-classification.md), write
```
B_j(v)=11·2^j(v+1)+9g(v),   j>=1.
```
The two physical counts are B_j(v) and 7B_j(v). Every pair in the entire bank occurs already from j=1:
```
B_j(v) = B_1(2^(j-1)(v+1)-1).
```
The address transformation simply moves trailing ones from the source to its companion; g is unchanged. Thus the leading upper relative density of synchronized values among odd integers is at most
```
(2/9) log(31/22) = 0.0762099447...
```
and the same upper relative density holds inside **every fixed compatible arithmetic progression**, including moduli divisible by 2 or 3. There is no local obstruction modulo any fixed modulus despite this shortage of global targets. This applies to synchronized all-companion profiles only; separate witnesses for p and for 7p need not lie in this family.

## Size and all-moduli laws on the same read

The [apex readout census](https://github.com/eliottcassidy2000/math/blob/d23da3d96a00c67f7f9a70d57402ca4a3b246598/01-canon/theorems/THM-4885-one-apex-join-representation-mass-pi2-over-12.md) gives, for each fixed j,
```
#{v : B_j(v)<=X} ~ (X/9) log(1+9/(11·2^j)).
```
This counts addresses and therefore bounds distinct values from above. For the joint law put F(v)=(g(v)-1)/2. In moduli (2Q,Q) for (v,F), the [short-voltage mixing estimate](https://github.com/eliottcassidy2000/math/blob/d23da3d96a00c67f7f9a70d57402ca4a3b246598/05-knowledge/results/chanpak_cyclic_mixing_20261115/README.md) gives uniformity after a long free middle block of bits from a fixed high prefix. It works for all Q, not only the coprime-to-six moduli in the [two-shear argument](https://github.com/eliottcassidy2000/math/blob/faaf19c1653ed0f2ec111064a0cb0c4ec9528079/research/euler-chan-pak-sevenfold-profile-odd-modulus-equidistribution.md).

Keep a fixed low suffix too. Applying it to the mixed middle state makes F uniform independent of the final address, because suffix updates add a deterministic function of the input address to its checksum. The final address remains uniform modulo the odd part of Q, since powers of two are invertible there. Now
```
(B_j(v)-1)/2 = 9F(v) + 11·2^(j-1)(v+1) + 4.
```
On the dyadic part the coefficient 9 is invertible, so the independent checksum supplies exact uniformity from the limiting uniform middle. On the odd part the two coefficients 9 and 11·2^(j-1) generate the unit ideal, so the address and checksum together supply uniformity, including at powers of 3. Hence an odd residue mod 2Q always has probability tending to 1/Q.

To keep the absolute cutoff simultaneously, use each dyadic length of v and fix outer quarters of its bits. The normalized real read B_j(v) is approximated by the product of the corresponding high-address and low-reversed endpoint readings with uniform error O_j(2^(-length/4)), by the [binary product formula](https://github.com/eliottcassidy2000/math/blob/d23da3d96a00c67f7f9a70d57402ca4a3b246598/05-knowledge/results/feedback_word_hamilton_spectrum_20261020/BINARY_PRODUCT_DENSITY.md). On that scale the limiting address factor is uniform on [1/2,1] and independent of the bounded coefficient factor, which is at least 11·2^j. Its product therefore has bounded density. Only a vanishing boundary fraction sees a different decision from the truncated real read. Conditional on the outer bits use the middle-block mixing above; summing the dyadic lengths gives
```
#{v : B_j(v)<=X, B_j(v)≡c mod 2Q}
  ~ (X/(9Q)) log(1+9/(11·2^j)),  c odd.
```
Taking j=1 and dividing by the number X/(2Q)+O(1) of integers in that progression proves the bound, with no claim about the primes in it.

## How many trailing-one presentations are actually duplicates?

For a fixed baseline address V, exactly 1+v_2(V+1) choices of j and v are absorbed into it, since the absorption map is reversible iff 2^(j-1) divides V+1. Among baseline addresses with B_1(V)<=X, the limiting tail law is
```
Pr(v_2(V+1)>=r)
  -> log(1+9/(22·2^r)) / log(31/22).
```
It follows by using exactly the address range of B_(r+1) for the numerator. The same formula holds when the counts are restricted to any fixed odd residue class, by the joint asymptotic. Distinct baseline addresses can still collide at one numerical target; this argument does not assume injectivity.
