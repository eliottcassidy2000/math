# Balanced same-shore reuse reaches the visibility ceiling with all four gates

The [balanced visibility witness](https://github.com/eliottcassidy2000/math/blob/97a12aac975a1376f5c52d8db1acdc284024bd2e/research/twin-pooled-live-prime-reuse-sharp-under-balanced-caps.md) achieves q/(RT)→1 with nearly equal named factors. Adapting the [sharp cubic witness's prime sieve](https://github.com/eliottcassidy2000/math/blob/9242023cde7235b606c0f6fc28612cfd732da11d/research/hardy-twin-pooled-same-shore-sharp-privacy-with-squarefree-gates.md) shows the balanced witness also survives every quotient-squarefree gate, with squarefree q.

Take a,b=a+2 odd and squarefree. There are positive-density choices: at each odd prime ℓ at most two classes mod ℓ² are excluded and the elementary large-square tail costs O(U/M+sqrt U) in an interval up to U. The factors are coprime. Set q=ab and fix the unit prime progression mod 2q with ap≡−2 mod b and bp≡−2 mod a. The two starts ap and bp produce quotient pairs

    (p,(ap+2)/b) and (p,(bp+2)/a).

The first members are prime. On writing p=p₀+2qj, the other forms have slopes 2a² and 2b². For odd ℓ|a, the first of these forms is a unit and the second excludes one j class mod ℓ²; for ℓ|b the roles reverse. At odd ℓ∤q, the two forms give exactly two distinct *reduced* classes of p mod ℓ², since coincidence would need ℓ²|(b−a)=2. There is no gate at 2. The limiting fraction of carrier primes for which both forms are squarefree is therefore

    ∏_(ℓ|q)(1−1/ℓ²)
    · ∏_(odd ℓ∤q)(1−2/[ℓ(ℓ−1)]).

For any finite cutoff this follows from prime counting in fixed progressions. For M<ℓ≤P^(1/4), with M past the factors of q, [Brun–Titchmarsh](https://www.math.columbia.edu/~goldfeld/Brun-Titchmarsh.pdf) on the reduced classes mod 2qℓ² gives O_q(P/[M log P]) exceptions among p≤P. For larger ℓ≤O_q(sqrt P), ignoring primality and summing the one-class count gives O_q(P^(3/4)+sqrt P). Dividing by the number of primes in the fixed carrier progression and then letting M grow yields the positive product and the full limiting fraction.

For primes passing these gates take X=(bp+1)/2 and Y=p−1. Both odd starts are in the octave when p is large. With cap R=b and T=(2X+2)/Y, first let p→∞ for fixed a, then let a grow along the squarefree pairs. This gives q/(RT)→1 and R/sqrt(q)→1, with **four nonzero quotient Möbius readings** at every witness. It is sharpness for pooled, cap-balanced incidence under the primitive gates. It does not give a uniform density at growing q or control the signs of the remaining quotients.
