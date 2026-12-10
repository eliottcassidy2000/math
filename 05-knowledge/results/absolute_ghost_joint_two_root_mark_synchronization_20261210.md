# One packet for many two-root marks: optimal polarities and universal synchronization

[Shannon's common missing-index construction](https://github.com/eliottcassidy2000/math/commit/e55ed870e1283512b9609cbc91156e15b47ea80f) realizes arbitrarily many individual marked spectra in characteristic two. Here we ask for the stronger requirement that the **same two roots** witness all nonzero marks on a field. Individual spectra alone do not enforce that requirement on a fixed carrier, but a finite enrichment can enforce it uniformly over the entire field tower.

Let \(b\) be odd, \(Q=2^a\), and put \(m_+=\gcd(b,Q-1)\), \(m_-=\gcd(b,Q+1)\). Given readouts \(r_i\), define the two sets
\[
P_+(a)=\{i:m_+\nmid r_i\},\qquad P_-(a)=\{i:m_-\nmid r_i\}.
\]
Each sign is a packet type: fixed roots or swapped roots. Then:

* There is a joint witness for a set of marks \(J\) if and only if \(J\subseteq P_+(a)\) or \(J\subseteq P_-(a)\). Each of these two sets is realized exactly by a single packet when nonempty. Thus at a fixed field two packets always suffice to cover all individually feasible marks, while one suffices exactly when their union equals one of the two sets.
* For a fixed carrier \(b\) and prescribed individually realizable split spectra \(S_i\), there is a unique divisibility-minimal choice of readout \(r_i\) (ignoring powers of primes outside \(b\)). It maximizes both sign sets simultaneously over every field, among readouts that preserve \(S_i\).
* Given arbitrary finitely generated \(S_i\) omitting 1, some finite common carrier and readouts realize them and are **fully synchronized in every field**: one packet makes precisely all individually feasible readouts nonzero whenever at least one is feasible. This carrier need not be the smallest carrier realizing just the individual spectra.

## Why two polarities are exact

An unordered witness at the two-root budget with some nonzero marked readout has two distinct nonzero roots \(z,z\zeta\) with \(\zeta^b=1\); this is the missing-power fiber condition in characteristic two. Frobenius either fixes both roots or swaps them. Thus the ratio order divides \(m_+\) or \(m_-\) respectively, and \(G_{r_i}\ne0\) exactly when the ratio order does not divide \(r_i\). Choosing a primitive root of order \(m_\pm\) maximizes the nonzero marks within that polarity. For the fixed sign use \(z=1\); for the swapped sign choose \(z^{Q-1}=\zeta\), which gives \((z\zeta)^Q=z\) because \(\zeta^Q=\zeta^{-1}\). The case \(m_\pm=1\) has no visible marks. This proves the two-packet statement.

The split spectra do not determine synchronization. For instance take \(b=15\) in \(\mathbb F_4\), and marks \(r_1=5,r_2=3\). Their split spectra are degrees divisible by 2 and 4, respectively. But \(m_+=3\), \(m_-=5\), so the first is fixed-only and the second swapped-only there. Changing \(r_1\) to 1 leaves its individual split spectrum unchanged (the clock of order 4 is redundant) and now both can be witnessed by the same swapped packet.

## The smallest readout on a fixed carrier

For \(q^e\Vert b\), the axis clocks \(n_j=\operatorname{ord}_{q^j}(2)\), \(1\le j\le e\), form a divisibility chain. Let \(j_*\) be the smallest index with \(n_{j_*}\in S_i\). If one exists, set \(v_q(r_i)=j_*-1\); otherwise set \(v_q(r_i)=e\). Any compatible readout has at least those valuations, since every enabled clock must belong to \(S_i\). The minimal choice retains every previously enabled clock, and any added clock also belongs to \(S_i\). Thus it preserves the exact spectrum. Divisibility-minimality also maximizes nonvanishing for each ratio order and therefore both sign sets. This chooses the markings separately but does not separate their eventual packet.

## One enriched carrier works throughout the tower

Let \(T\) be the lcm of all minimal generators of the split spectra (take \(T=1\) if none). In addition to axes needed to realize those generators, require the carrier to supply a clock of order \(2d\) for every divisor \(d\mid T\) with \(2d\in S_i\) for at least one \(i\). Such a clock is available via the same primitive-prime construction as before; order 6 uses the prime-power axis 9, and overlapping requested orders on a single prime are supplied by a sufficiently large cap. Choose the divisibility-minimal readouts for this enriched carrier. Each added clock is visible at every mark \(i\) with \(2d\in S_i\), and no clock enters a forbidden split spectrum.

For field degree \(a\), put \(d=\gcd(a,T)\). The feasible unordered marks are exactly those with \(2a\in S_i\), which is equivalent to \(2d\in S_i\): for every minimal generator \(n\mid T\), the test \(n\mid2a\) is the test \(n/\gcd(n,2)\mid a\). All these marks see the particular clock of order \(2d\) on the enriched carrier. A primitive ratio at that prime-power axis admits an unordered packet over \(\mathbb F_{2^d}\) (it divides the order of its quadratic extension and is either fixed or inverted over the base). This single packet also lives over \(\mathbb F_{2^a}\), and witnesses every feasible mark; the individually infeasible ones vanish on every packet. Thus the enrichment works for all degrees at once, with at most one extra requested clock per divisor of \(T\). It retains the difference between a shared witness and a family of witnesses, without asserting that this finite carrier supplies a global arithmetic realization.
