# A reciprocal gap checksum recovers the hidden alternating amplitude

[Hadamard's alternating-amplitude phase table](https://github.com/eliottcassidy2000/each-problem/blob/8b9840095b2f6c1552961e81032941396bce0e7c/gilbreath/alternating-amplitude-prime-divisors-and-odd-length-phases.md) counts admissible gaps and starts, while [Euler's amplitude-cost law](https://github.com/eliottcassidy2000/math/blob/cf68a18b9dbdc68cf1124404fc9c11ceb9fdd7e4/research/gilbreath-wheel-amplitude-cost-sampling-exponent.md) keeps the weight distribution, which only sees whether a prime divides the amplitude. The **named gap support** contains strictly more information: a single reciprocal sum reconstructs the amplitude modulo every informative prime, with no start counts.

Take n=2m+e, e∈{0,1}, and first gap a in a tape alternating a,a+d. For an odd prime p let A_p be the set of a modulo p admitting a starting point with all n vertices nonzero. Put
```
U_p = sum_(a in A_p, a≠0) a^(-1) in F_p.
```
If p>n, A_p=F_p and gives no information. For p≤n, A_p={0} if and only if d=0 mod p, except that the formula below will also distinguish that case when U_p vanishes for another reason. For d≠0 mod p and j=p−m,
```
d U_p = -2                              if p≤m+e,
d U_p = -2(2j−1)                        if p>m and e=0,
d U_p = -4(j−1)+1/(j−1)                 if p>m+1 and e=1.
```
The relevant constant is nonzero for every odd p≤n unless n=p with e=1. In that exceptional prime-endpoint case A_p=F_p for every nonzero d; the ambiguity is all p−1 unit amplitudes, not just an ambiguity of this checksum. Thus a single named support identifies d modulo the full odd squarefree wheel for even n, and for odd n except possibly the single endpoint prime n. At that endpoint it still identifies whether d=0.

## Why the reciprocals are easy

The lanes have common step 4a+2d. If it vanishes, the special gap has a=−d/2 and contributes −2/d to U_p. If p divides d, any other step gives two starts at normalized distance 1/2, whose intervals cover the wheel when p≤n, establishing the singleton case. If p≤m+e, any nonzero step covers the wheel using just the longer lane. For the remaining cases, assume d≠0 and normalize the start offset by h=a/(2a+d). In the even case the admissible finite offsets are h=0,±1,…,±(j−1), with h=1/2 excluded from parametrization but outside this range. For h≠0,
```
d/a = h^(-1)−2.
```
Pairing h and −h cancels their reciprocal terms and leaves −4 per pair, plus −2 from the special zero-step gap. The extra vertex in the odd case removes only h=−(j−1), so subtract its contribution −1/(j−1)−2 to obtain the third formula. At p=n, j=(p+1)/2 and the odd support has 2j−1=p phases, all of F_p; the formal h=1/2 excluded by the parametrization is precisely the removed phase of the interval description, not a physical gap address. The odd constant can vanish only when 2(j−1)=±1 mod p. In its range 2≤2(j−1)≤p−1 only p−1 is possible. This characterizes the stated exception without any census.

A useful local inverse when p=n≥5: restoring start counts makes the special gap a=−d/2 the unique maximizer, with p−2 starts versus at most (p−1)/2 for all others. At p=n=3 all three gap counts are one for d≠0, so counts still cannot distinguish the sign of d. Reading the full marked joint set can do so there: the special zero-step gap a=−d/2 has allowed starting point d, whereas the nonsingular gap a=0 has allowed starting point −d (take x to be added to the displayed offsets).

## Carry and scope

Recovering d mod the product of the informative primes is a direct CRT inverse, not a sampling estimate. Unnamed gap counts and unordered weight histograms cannot enact this inverse: all unit d have the same counts locally. The first-gap label and the fixed lane order are essential. Checked directly in 14,029 (p,m,e,d) cases at odd primes ≤53, using the union of the two actual offset sets (not the harmonic formula) to construct each support. Even on infinite admissible families this does not give any consecutive-prime frequency or a bound for Gilbreath.
