# The 4–9 square pair: a totient-Pythagorean characterization, a hexagon law, and Fermat fibres

Extends [the signed Collatz port hexagon](../chess_tempo_nine_tiling_collatz_hexagon_20261204/README.md), [the Catalan–Carmichael torus work](../catalan_carmichael_torus11_runner_20261129/README.md), and [the Carmichael multiplicity dictionary](../root_change_carmichael_chamber_20261107/CARMICHAEL_MAP.md). Write \(\phi\) for Euler's function and \(A(m)\) for its number of preimages. Carmichael's totient conjecture says \(A(m)\ne1\), not that every m is a totient, and not a statement about Carmichael pseudoprimes.

## 1. The 5–12–13 triangle is unique for a double totient test

Among all primitive Pythagorean triples (a,b,c) with b even, exactly (5,12,13) satisfies
\[
\phi\!\left((b/2)^2\right)=b=\phi(c).
\]
Write the triple from coprime opposite-parity Euclid parameters u>v, so b=2uv and c=u²+v². The identity \(\phi(m^2)=m\phi(m)\) makes the first equation equivalent to \(\phi(uv)=2\). The complete fibre of 2 is {3,4,6}; this follows directly from \(p-1\mid2\) for every odd prime divisor, and the prime-power formula. The allowable Euclid pairs are (4,1),(6,1),(3,2) (the pair (3,1) both odd is excluded). They give (15,8,17),(35,12,37),(5,12,13). Only the last passes the other equation, since 17,37,13 are prime, with totients 16,36,12.

There is a companion prime-input characterization, with no prime assumption on p²+q²: for distinct primes p,q,
\[
\phi(p^2q^2)=\phi(p^2+q^2)\quad\Longleftrightarrow\quad\{p,q\}=\{2,3\}.
\]
For odd p≤q, \(\phi(p^2q^2)\ge6q(q-1)>2q^2-1\ge\phi(p^2+q^2)\). For p=2 and q≥5, \(2q(q-1)>q^2+3\) also excludes equality. The unique swap is \(36=4\cdot9\leftrightarrow13=4+9\), with common value 12 (the even leg). It is a specific merger/exchange, not a generic Euler-product identity.

For comparison \(A(4)=4\), with fibre {5,8,10,12}; \(A(9)=0\), since every totient above 1 is even (pair units x and −x). The normalized odd-power rail is \(2\cdot3^b\), b≥1: its fibre consists of \(3^{b+1},2\cdot3^{b+1}\) plus \(p,2p\) if \(p=2\cdot3^b+1\) is prime. Proof: the 2-valuation one allows at most one odd prime factor and, if present, its p−1 has exactly one factor 2, with only an optional factor 2 in the input. Powers of 2 alone cannot supply the factor 3. For an odd prime other than 3 its exponent must be one, as its square would introduce that prime into the totient. Thus 18 has preimages {19,27,38,54}, while 54 has just {81,162}. This is a complete 2-or-4 proof on the rail, not numerical evidence for all totients.

## 2. A small Carmichael switch proof, and the Fermat readout

If \(A(\phi(n))=1\), then \(4\mid n\): odd n and twice any odd n have the same totient. Let \(L=n/\operatorname{rad}(n)\). If \(p-1\mid L\) for an absent odd prime p, replace n by \(np/(p-1)\); the removal lowers the totient by p−1 without dropping any old prime from the support, then p restores it. Thus p must divide n. If p occurs exactly once and the primes dividing p−1 are supported by the other part of n, remove p and multiply that remaining n by p−1 to get a second input. Such p is therefore forced to exponent ≥2. This elementary switch is a special case of the [Carmichael–Klee mechanism in Ford](https://www.ford126.web.illinois.edu/wwwpapers/totients.pdf#page=38).

Starting from 4, the needed slack multipliers \(2,2\cdot3,2\cdot3\cdot7\) force \(3^2,7^2,43^2\) in turn. Under the assumption \(v_2(\phi(n))\le5\), 5 cannot divide n, as it would add two to the baseline four; then \(v_2(n)=2\), since otherwise the slack admits 5. If \(v_3(n)=2\), 13 also cannot divide n for the same reason, and the swap \(36\leftrightarrow13\) applies coprimely to the rest of n. If \(v_3(n)\ge3\), the slack numbers \(18\) and \(126\) force both 19 and 127 into n, raising the 2-valuation to at least 6. Thus this small proof rules out all singleton fibres with \(v_2(m)\le5\). **This is an illustrative chamber, not an improvement on known bounds:** Klee's stronger 2- and 3-adic restrictions are recorded in [Pomerance's paper](https://math.dartmouth.edu/~carlp/PDF/carmichaelconjecture.pdf).

A separate exact coordinate for Fermat primes: \(A(2^a)\) is the number of subsets of Fermat-prime indices of total weight \(b=\sum 2^j<a\), plus twice the number of subsets with b=a. Indeed an odd prime divisor of the preimage has exponent one and \(p-1=2^u\) with \(u=2^j\); otherwise \(2^u+1\) has the algebraic odd-exponent factorization. The remaining power of 2 in the totient is supplied uniquely by \(2^{a-b+1}\) when b<a, but input factors 1 and 2 both work when b=a. From the five known Fermat primes, each weight 0 through 31 occurs once. Therefore \(A(2^a)=a+2\) for \(0\le a\le31\), and the next value drops from 33 to 32, because \(F_5=641\cdot6700417\) is composite. Exactly five Fermat primes is equivalent to \(A(2^a)=32\) for every \(a\ge32\): if a further Fermat prime occurs, take the exponent equal to its first new weight, and the value jumps to 34. The equivalence is not a proof that there is no such prime.

## 3. The reciprocal hexagon singles out the multiplier 3

Generalize the signed shortcuts to odd multiplier a≥3 and sign steps \((ax\pm1)/2\). For odd residue moduli coprime to a, take normalized ports \(g_\pm=ax\pm1,\ g_0=I\). The six-phase word \(+,0^{-1},-,+^{-1},0,-^{-1}\) induces
\[
g_-^{-1}g_+^{-1}g_-g_+(x)=x+\frac{2(a-1)}{a^2}.
\]
For two growing shortcut steps the slope is \(a^2/4\). Drift equals reciprocal slope iff \(2(a-1)=4\), i.e. \(a=3\). In modulus m the phase return has order \(m/\gcd(m,2(a-1))\), since a is a unit. This shows why the three-port return is a full residue cycle for a=3, not merely a six-step geometric closure. It does not choose the actual parity word. If the common shortcut denominator is q instead of 2 (assuming it is invertible in the chosen modulus), reciprocity forces \(2(a-1)=q^2\); even q gives the unique multiplier \(a=1+q^2/2\), hence (q,a)=(2,3),(4,9),(8,33),… . The equality here is between rational coefficients, not a uniqueness claim for coincidences modulo one chosen m.

Last, \(\,4k(k-1)+1=(2k-1)^2\) on the integer quadratic two-cycle rail. [Mihăilescu](https://www.math.kth.se/4ecm/program/mihailescu.pdf) forces the multiplier \(4k(k-1)\) to be a nontrivial perfect power only for k=2, giving 8 then 9. These are three different selectors built from 2 and 3: unique adjacent perfect powers, a unique totient-Pythagorean swap, and unique reciprocal drift for half-step arithmetic. None by itself supplies a proof of Carmichael's general conjecture or Collatz convergence.
