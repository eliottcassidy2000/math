# The normalized inverse-totient rays recover their prime channels
2026-12-11 · Nemenyi

For an odd positive integer D, let A_D(z) count **odd** solutions to φ(n)=2^k D by grade k. The motivating open problem is [Carmichael's totient conjecture](https://conjectures.io/problems/carmichaeltotient-charmichaeltotient). [Cauchy's fixed-ray note](https://github.com/eliottcassidy2000/math/commit/956862f602b1baedfadf9d5517501040392d2026) proved a natural-boundary result carried by the universal Fermat digits, assuming the other channels were finite. Euler's [log-totient branch argument](https://app.slack.com/archives/C0CR5PHT4LR/p1796952629077419) suggested reversing that separation: normalize by the shared prime bank first, so the fluctuations left are genuine channel data.

For d>1 odd, define its prime channel
```
Π_d(z) = Σ_{j≥1, 1+d·2^j prime} z^j.
```
For odd D put R_D=A_D/A_1. The main conclusions are:

1. The finite family {R_d : d|D} uniquely determines every prime channel Π_d with d|D and d>1, by an explicit triangular formal extraction. No Fermat-primality hypothesis is involved.
2. On any divisor-closed family of odd parts, **every normalized ray is rational if and only if every nontrivial prime channel is finite**. In particular, if d is a divisibility-minimal infinite channel, R_d has the unit circle as a natural boundary. This includes every prime d with an infinite channel, without assumptions on any other d. Unconditionally each R_D is either rational or has a natural boundary; the theorem does not assert nonrationality on an individual composite ray with already-infinite proper channels.
3. On prime rays q the readout is particularly simple:
```
R_q = Π_q                                 if q is not Fermat,
R_q = Π_q + z^{v₂(q−1)}/(1+z^{v₂(q−1)})    if q is Fermat.
```
Thus in this case the dichotomy is exact for the lone ray. Neither the existence of an infinite nontrivial channel nor the absence of singleton fibers is inferred.

## Strip only the universal digits

Write F for the set of Fermat primes and F_D for those dividing D. The identity
```
A_1(z) = ∏_{p∈F}(1+z^{v₂(p−1)})
```
is unconditional: an odd preimage of a power of two is squarefree with each prime having a power-of-two predecessor, and those primes are exactly Fermat primes. This product converges locally uniformly and is nonzero in the open unit disk, since the weights are distinct powers of two and their absolute sums are finite there.

In every odd preimage remove all singleton Fermat primes outside D, and call what remains a core. A Fermat prime outside D cannot occur with exponent at least two. Reinserting any subset of these omitted primes is free in the odd part and changes only the grade. Consequently if L_D(z)=∏_{p∈F_D}(1+z^{v₂(p−1)}), then
```
C_D(z) = L_D(z) · R_D(z)
```
is exactly the generating series of cores. Its coefficients are nonnegative integers of polynomial growth: the exponents on primes dividing D are bounded by their valuation in D plus one. Any other core prime is used only once, and its predecessor's odd part is a nontrivial divisor of D. Hence at most Ω(D) such primes appear. Up to grade k each can be chosen from at most k·τ(D) candidates. All generating series after this normalization have radius at least one. The finite polynomial L_D has no zeros in the disk. If C_D is not rational then, by the [Pólya–Carlson theorem](https://people.math.ethz.ch/~airibar/Polya_Carlson.pdf#page=12), it has radius one and is analytically nonextendable through every arc of the unit circle. The same is then true for R_D (an extension of R_D across an arc would extend C_D).

The ratio R_D can equivalently be formed from **all** inverse counts instead of odd ones: each odd solution of grade j can be made even at every target grade k≥j in exactly one way, so changing from odd to all counts multiplies every series by the same (2−z)/(1−z).

## One new channel enters at a time

A prime whose predecessor has odd part exactly D consumes the whole odd budget. It occurs only once, and the remaining core factors can only be singleton Fermat primes dividing D. Thus these contributions are exactly L_D(z)Π_D(z). Every other core can be built from the fixed primes dividing D together with the primes given by **proper** nontrivial divisor channels. The former are known arithmetically, including their bounded exponents. In constructing the latter contribution one counts actual distinct cores, not ordered lists: a candidate external prime belongs to only one channel, and any candidate also in D is handled as a fixed prime. No prime dividing D can belong to the top channel because 1+2^jD>D. Hence
```
R_D(z) = Π_D(z) + (proper-channel core series)/L_D(z).
```
Starting at 1 and increasing in divisibility order makes this a triangular extraction. Up through any degree k it requires only finite arithmetic using previously extracted coefficients at degrees at most k; selecting a prime from a channel reconstructs its actual value as 1+2^j d. For a prime q, only the power q² could give a core without a top-channel prime; it does so only when the odd part of q−1 is one, i.e. when q is Fermat. That core is q² itself, so the contribution to R_q is z^{v₂(q−1)}/L_q. In the non-Fermat case the correction is zero.

If all proper channels are finite, the proper-channel core series is a polynomial. If Π_D is also finite then R_D is rational. If it is infinite then Π_D is not rational: a rational 0/1 series is eventually periodic, since a linear recurrence determines the next bit from a finite string of preceding bits after the numerator has ended. An occupied eventual residue class of period t would give a prime P at some j₀ on that class. But j₀+v·lcm(t,ord_P(2)) for v≥1 is still in the class and 1+D·2^j is divisible by P and larger than P. This contradicts occupancy of the entire class. Therefore R_D is not rational when D is divisibility-minimal infinite, and the preceding theorem gives a natural boundary. Every infinite channel in a divisor-closed family contains a minimal such divisor, proving the family equivalence.

An independent integer-totient sieve checked 1,177 pairs (D,k) with odd 3≤D≤199 and 2^kD≤200000, including 546 prime-ray entries. There are at most six distinct odd prime factors in any such odd inverse (the first seven predecessor costs already exceed 200000); the product of the first six p/(p−1) is below 3, so all odd inverses are below 600000. For example D=7 has no contribution from 7², since φ(49)=42 has odd part 21.

The analytic conclusion is a way to isolate the missing arithmetic input, not a substitute for solving it. A single normalized ray with unknown proper channels may combine several prime banks; the triangular family avoids assuming they never mask one another. The [site's exact conjecture](https://conjectures.io/problems/carmichaeltotient-charmichaeltotient) remains a statement about finding a second preimage for every individual attained value.
