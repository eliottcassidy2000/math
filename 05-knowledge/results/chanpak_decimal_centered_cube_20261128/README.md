# The 1000 + 24 identity lifts the marked cubic clock to 64 phases

2026-11-28. The [March tower-crossing work](../deep_numerology.out) noted \(2^{10}=10^3+4!=1000+24\). Dividing by \(2^3\) gives \(5^3+3=2^7\). This is an exact change of slope in the [marked Mills clock](../chanpak_mills_buenos_aires_periodic_20261128): replace the derivative \(3\) of cubing at either sign by the signed ordered-join multiplier \(-5^3\). The replacement survives more than the original eight phases. At midpoint valuation seven a quadratic carry makes it work **one bit past** the precision at which the two slopes agree. The resulting marked pair has period **64 modulo \(32768\)**.

## 1. Two occurrences of 24, with distinct roles

Cubing the marked pair \((\delta-1,\delta+1)\) adds \(6\delta^2\) to its gap of two. At \(\delta=2\) the gap is \(3^3-1^3=2+24\), so \(3\cdot2^3\) is exactly the first nonzero even-midpoint gap correction, rather than a spare term in an analogy. This midpoint is **not** on the mod-1024 clock: its correction 24 is visible there. The connection to the clock comes from dividing the original equation by eight, which gives \(3\equiv-125\bmod128\).

To separate the two roles, write each endpoint as \(x_\sigma=\sigma+\delta\), \(\sigma=\pm1\), and let \(k=v_2(\delta)\ge1\). The exact identity is
\[
x_\sigma^3-(\sigma-125\delta)=
\delta(128+3\sigma\delta+\delta^2).
\]
Here \(125\) is a realizable count: take three ordered copies of the four-vertex count-5 tournament. But the signs and subtraction of endpoint marks are **arithmetic**, not physical joining operations that would preserve the integer gap. A new literal edge at a new height is still constructed by the wheel.

## 2. Exact finite-precision classification

Write \(\delta=2^ku\) with \(u\) odd. The largest \(b\) for which cubing agrees **at both endpoints** with the common centered rule \(\sigma-125\delta\bmod2^b\) is
\[
b_{\max}(k)=
\begin{cases}
2k,&1\le k<7,\\
15,&k=7,\\
k+7,&k>7.
\end{cases}
\]
For \(k<7\) the middle term in the bracket has uniquely least valuation \(k\). For \(k>7\) the constant term has uniquely least valuation 7. For \(k=7\), divide the bracket by \(128\). The two resulting values are \(1\pm3u+128u^2\); one is 2 mod 4 and the other is 0 mod 4. The minimum valuation of the two errors is exactly \(2k+1=15\). This works for **every** odd \(u\).

In the exceptional case \(k=7,b=15\), the normalized midpoint runs modulo \(2^8\). Both marked endpoints follow
\[
u\longmapsto -125u \equiv 3u+128\pmod{256}.
\]
One sees the missing bit directly: \(3\sigma 2^7u^2\equiv128\bmod256\) for either sign, whereas \(3\) alone does not give the transport at this precision. The multiplier \(-125\) has order 64 modulo 256, since it is 3 mod 8 and squaring increases \(v_2((-125)^{2^j}-1)\) by one starting at valuation 3. Any return exponent must be even; an additional odd factor does not change that valuation. The modulus \(2^{15}\) is also the size of the labelled six-vertex tournament space, a numerical alignment not needed for the transport. The phase orbit is 64 long for every odd initial \(u\); the endpoint sign remains visible modulo 128. At \(k=5\), the table instead gives \(b=10\), phase modulus 32, and the original period 8. At \(k>7\), the longest **signed-125 agreement** has phase modulus 128, with period 32. This last restriction is specific to the signed-125 model, not to general cubic phase clocks.

The endpoint obstruction at the next lift is sharp. For \(k=7\), matching just the plus mark modulo \(2^{14+r}\) is the unique odd root condition \(1+3u+128u^2\equiv0\bmod2^r\), and matching the minus mark replaces \(u\) by \(-u\). Each solution lifts uniquely: adding \(2^r\) to the odd representative changes precisely the next bit of the polynomial, since its derivative is odd. But already modulo 4 the required residues are 1 and 3 respectively, so no common lift exists at \(b=16\). Two individually liftable marks are not a jointly liftable edge.

By the [fixed-modulus critical selection and programmable Mills tree](../chanpak_mills_buenos_aires_periodic_20261128), all 64 requests can be made by literal Farey flips, in almost every sufficiently large odd \(3/2\) shell simultaneously. For fixed \(c>3/2\) they can be programmed to recur along an infinite Mills tree. Any fixed compatible odd-prime Buenos Aires filters can still be imposed by CRT. No infinite chain at \(c=3/2\) or exact prescribed absolute height follows.

## 3. What the five-vertex split does and doesn't explain

The [March accounting](../../../07-reflections/tower-crossings-honest-assessment.md) identifies the 24 as the labelled copies of the regular carousel, with automorphism group of order five. One can prove the size directly for the order-five stratum: invariance under a 5-cycle forces a Cayley orientation with outgoing increments chosen one from each pair \(\{\pm1\},\{\pm2\}\). The four choices are isomorphic by multiplication by units mod 5. Each vertex's stabilizer is trivial: it preserves separately the two outneighbors and two inneighbors, and a nontrivial permutation of either doublet would reverse its internal arc. Orbit-stabilizer now gives \(|\operatorname{Aut}|=5\), hence \(5!/5=24\). The separate uniqueness of the regular five-vertex tournament is recorded in [the five-vertex census in Finding and counting small tournaments](https://math.haifa.ac.il/raphy/papers/k-count-tour.pdf) and can also be checked in the replay.

The remaining 1,000 labels can be put in **\(C_5\)-equivariant**, but not \(S_5\)-equivariant, bijection with the \(10^3\) ordered triples of edges (repetitions allowed). In fact for a subgroup of \(S_5\), equivariance of *some* bijection is possible exactly for the trivial group and the order-five groups:

- A fixed 5-cycle acts freely on the complement of the regular stratum and freely on edge triples, giving 200 free orbits on each side. Match arbitrary orbit representatives, then transport. There is no canonical matching claimed.
- A nonidentity involution has a swapped pair, so fixes no tournament, while that unordered edge gives a fixed constant triple.
- A 3-cycle fixes exactly one unordered edge, hence one constant triple. It fixes 16 tournaments, all outside the regular stratum: there are two choices for its internal cycle, two each for contact to each of the two fixed vertices, and two for the edge between those vertices. The regular stratum has automorphism group of order five.
- By Cauchy's theorem any other nontrivial subgroup of \(S_5\) has one of the obstructing orders, unless its order is five.

So the equality of cardinalities alone neither supplies a natural \(S_5\)-symmetric construction nor explains the period numerically. The actual clock mechanism is the centered binomial identity in §2. The repeatable bridge to the earlier [marked-periodicity work](../chanpak_bott_cayley_periods_20261115/BOTT.md) is that preserving the two marks, rather than preserving only a midpoint, changes the answer at the next precision.

## Replay

Run python3 replay.py. It checks the precision table across representative dyadic midpoints, the full 64-step clock, unique separate Hensel lifts, and the fixed-point and orbit counts of the labelled five-vertex split. Run node wheel_replay.js for 64 literal residue-and-cubic-shell decodes from a common parent, plus two genuinely nested steps, starting at a 5,757-bit root.
