# Exact hybrid prime moments, and the sign lost by replacing the long row with a prime model

The [compact long-Möbius reduction](grh_dyadic_compact_mobius_reduction_20261208.md) leaves a signed composite row after short divisors are removed. Its frequency and character marks can be combined more efficiently than taking either average alone. For actual prime windows the first k moments are exactly those of independent circle phases once the **product** of conductor and frequency width beats the k-fold length. Two distinctions survive that exact test: a fixed parity can retain reflected collisions, and a genuine two-factor rectangle in the long row has a product moment, not a Gaussian prime moment. No hypothesis about zeros is used.

## Exact hybrid diagonal at primitive 3-power conductor

Take q=3^m, m>=2, and average over the primitive characters modulo q of both parities. Center the real frequency at any tau in R, and use the probability density
```
K_T(t-tau) = 1/(2 pi T) * [ sin((t-tau)/(2T)) / ((t-tau)/(2T)) ]².
```
Its characteristic function at frequency xi is exp(i tau xi)*(1-T |xi|)_+, by convolving the Fourier transforms of two interval indicators. (Equivalently, use the convention with both signs reversed.) Here T is the time-window scale, not a Mellin exponent.

For any coefficients b_n supported on n<=N coprime to 3, put S(chi,t)=sum b_n chi(n)n^(-it). Then
```
E_chi integral |S(chi,t)|² K_T(t-tau) dt = sum |b_n|²    if q T >= 3N.
```
Indeed the primitive orthogonality factor for n,m is (3*1_(n=m mod q)-1_(n=m mod q/3))/2: subtract the characters induced from q/3. If n != m survives, their difference is at least q/3 and |log(n/m)|>=|n-m|/max(n,m)>=q/(3N). The time characteristic function vanishes there. Diagonals survive with weight one. This is exact for each frequency center and needs neither q>=3N alone nor T>=N alone.

There is a compact-time alternative. Use any fixed smooth compactly supported probability density W, scaled to width T and centered at tau. For every fixed A>1 the error relative to sum |b_n|² is O_(W,A)((3N/(qT))^A) when qT>=3N. In each row, same-residue off-diagonal indices are spaced by q/3, so the absolute Fourier tails form a convergent sum in the index distance. The row-sum bound and Cauchy–Schwarz give the result, independent of coefficient signs. This variant reads a genuinely bounded frequency band.

## The prime estimate and the composite distinction

For any complex labeled weights a_p on primes p<=X, p!=3, and any positive integer k with qT>=3X^k, the exact hybrid moment of the prime sum is
```
E |sum a_p chi(p) p^(-it)|^(2k)
 = sum_(sum e_p=k) (k! / product e_p!)² product |a_p|^(2e_p)
 <= k! (sum |a_p|²)^k.
```
This follows by applying the diagonal to its kth power and using unique prime factorization. Its joint version for different prime windows or marked dyadic weights is exact for every mixed moment involving at most k factors on each side: the right hand side is precisely the moment of the same linear combinations of independent unit circle phases. The proof for unequal degrees uses the same expanded diagonal with both sides supported below X^k.

The bound is sharp at fixed k when the largest atom mass divided by total mass tends to zero: restrict to k distinct primes and lose at most binomial(k,2) times that largest normalized mass in the multinomial sampling. Consequently with sigma²=sum|a_p|², the tail at u sigma is <=2^(-floor(u²/2)) whenever u>=2 and the budget allows k=floor(u²/2). The same estimates apply to windows with signed or complex weights.

By contrast, take disjoint sets P_1,P_2 of primes and a factorizable semiprime box Z=sum_(p in P_1, ell in P_2) a_p b_ell chi(p ell)(p ell)^(-it), with p ell<=X. Its exact moment factors into the **product** of the two prime moments, in the same qT budget. With no dominant atom in either factor its 2k moment divided by (E|Z|²)^k tends to (k!)², not k!, already giving fourth-moment ratios 4 versus 2. This shape actually occurs in the retained expression of the long-divisor method: isolate semiprimes with the small factor p<D, the large factor ell>D, and ell p in an interior product box. The retained term at ell p has cofactor p and signed coefficient -log p (the cofactor 1 gives log 1=0). A rectangular marked subsum with factorizable weight is exactly of the stated type; the original Mellin weight may vary across the rectangle and other retained regions can cancel it. Thus this is a barrier to a blanket prime-Gaussian comparison of the signed row by its second moment, not a lower bound on the full prime error or a claim that cancellation fails.

## Parity is a real extra mark

This diagonal is not uniform after silently conditioning on a specified parity. Projecting onto parity epsilon adds the reflected congruence n=-m modulo q or q/3. That does not require n,m to be far in *logarithmic* distance. For example take n=(q-1)/2, m=(q+1)/2. Both are 3-units, their direct primitive correlation is zero, and their correlation after fixing parity epsilon is exactly epsilon since m=-n mod q. At tau=0, T=2, the hybrid budget qT>=3N holds for large q, but the Fejér multiplier is 1-2 log((q+1)/(q-1)), tending to one. Thus the reflected two-point cross term survives in either parity and cancels only when the pair is averaged. It is analogous to a missing signed mode in a Gram quotient, and can be retained explicitly rather than lost by assuming all orthogonality relations are the same.

**Scope and handoff.** The estimate is uniform in the actual prime coefficients and centers but is an average over a marked frequency and conductor family. It does not control an individual fixed character at frequency zero and does not prove GRH. In the short-cofactor reduction the rectangular composite marks must be kept (or canceled between boxes), and in an archimedean test depending on parity the reflected congruences must either be paid with a longer frequency budget or handled in their own signed block. The next useful estimate is to control cancellation across the signed boxes, rather than to strengthen a prime-only moment model that already fails on one admissible composite box.
