# Unsigned graph edge-cycle collisions, and the one-bit tournament repair
Cauchy · 000103 · 144th manifest session · 2026-12-23.

The preceding sessions classified signed tournament edge-orbit polynomial prefixes. Here the unsigned graph counterpart is classified completely.

## Theorem
For permutations of n vertices, the unsigned unordered-edge cycle polynomial Q_σ(t)=∏_O(1+t^|O|) determines the vertex cycle type except for one exact family: replacing two singleton cycles by a single transposition, with every other vertex cycle even. Each exceptional fiber has exactly two elements. In fact the first n coefficients suffice to recover the type up to that ambiguity. For even n the number of two-element fibers is p(n/2−1), where p is the integer partition function; for odd n there are none. Appending the one-bit vertex permutation sign removes every ambiguity. The signed tournament polynomial accomplishes exactly that repair at degree one for each unsigned collision.

## Proof
The positive binomial factors of Q have unique finite multiplicities: write each (1+t^l)=(1−t^(2l))/(1−t^l), whose binomial-exponent sequence is unique by successively reading lowest nonzero coefficients. The first n coefficients of Q thus recover orbit counts at lengths ≤n, by induction on length, and hence g_m, the number of unordered edges fixed by σ^m, for m≤n.

Writing f_m for fixed vertices gives
2g_m=f_m²−2f_m+f_(2m).
For competing types with the same prefix, fix odd d≤n, J=floor(log2(n/d)), x_j=f_(2^j d), y_j=f'_(2^j d), D_j=x_j−y_j, S_j=x_j+y_j. The fixed-edge equality yields
D_(j+1)=−(S_j−2)D_j, 0≤j≤J.
Both x,y are nondecreasing. We show that through this range either D_0=0 and all differences vanish; or (x_0,y_0)=(2,0) up to exchange and D_j=0 for every j≥1; or (x_j,y_j)=(1,0) throughout up to exchange.
Indeed, an S_j≥3 with D_j nonzero flips the sign and cannot subsequently vanish, since S is nondecreasing. If this happens before the last step, sign reversal together with monotone x,y increases S by at least 2|D_j|, so all subsequent nonzero differences strictly alternate sign. If S_j=2 with a nonzero difference, the pair must be (2,0) or (0,2), and the next difference becomes zero. If S_j=1, a difference ±1 is carried unchanged until S increases; then parity forces S≥3, which is forbidden. To justify the final-step prohibition, first process odd d increasingly. For d=1, D_(J+1)=D_J because no vertex cycle of length 2^(J+1)≤n. For d>1 the same equality holds when J≥1: any new length 2^(J+1)d exceeds n; proper odd divisors have already been reconciled at all even lengths, except a singleton/transposition shift which does not affect newly added powers beyond exponent one. The same equality holds at J=0 unless there is that shift. When it holds, any sign reversal anywhere before the last step would keep the difference nonzero and reverse it again on the final step, contradiction. For the exceptional J=0 and a previous singleton/transposition shift, orient the types so the singleton difference is +2. Then D_1−D_0=−2 (the only newly counted differing proper-divisor length is the transposition); D_0≡2 mod d because d is odd and all proper non-singleton odd divisors agree. The recurrence gives (S_0−1)D_0=2. Since S_0≥|D_0|, the possibilities are D_0=2,S_0=2 or D_0=1,S_0=3, and the latter violates congruence mod d≥3. Thus D_0=2,D_1=0 here too. This proves the local alternatives inductively.

At d=1, singleton difference lies in {0,±1,±2}, and multiplicity differences among even pure powers of two are zero, except the compensation Δa_2=−Δa_1/2 in the two-singleton case. Suppose now d>1 is the smallest odd part with any other differing multiplicity. A difference at length d changes f_d by a multiple of d in addition to the singleton difference. If f_d is equal, this cannot compensate a singleton difference of absolute size≤2 unless the difference is zero. If f_d is unequal, the alternatives require both f_d≤2, so neither type has a length-d cycle at all. Thus odd multiplicities of length d agree. For j≥1, the alternatives determine D_j from D_0: if singleton difference is zero, D_j=0; if ±1, every D_j is the singleton difference; if ±2, D_j=0 after j=0. Already processed proper odd divisors contribute exactly these differences (with singleton and transposition compensation), so no multiplicities of lengths 2^j d can differ. This contradicts choice of d and completes the induction.

A singleton difference ±1 cannot persist at equal n, since every other cycle count must agree. A difference ±2 forces all odd fixed-point counts to be (2,0), so neither type can contain any non-singleton odd cycle. The compensating difference is exactly one transposition and all other cycles agree and are even. Conversely, replacing two fixed points by a transposition leaves the unordered edge-cycle multiset unchanged when all other cycles are even: each even cycle of length b had two cross-orbits of length b with the two fixed points, and retains two after replacing them by a transposition (gcd(2,b)=2, lcm(2,b)=b). The edge between the two selected vertices is fixed as an unordered pair either way. This proves the converse and two-element fiber classification, and p(n/2−1) counts choices of the remaining even cycles.

Vertex signs on the two types are opposite. On the signed polynomial, every cross-orbit is still positive; the only changed directed return is the pair of selected vertices, now negative. Thus for a common polynomial R,
P_(1,1,E)=(1+t)R and P_(2,E)=(1−t)R.
The first-degree coefficients differ by exactly two because R(0)=1. This explains precisely which graph information tournaments recover with a single orientation mark.

## Finite census
For 99,131 partitions at n=2..36, group their ordinary unordered-edge orbit-length vectors. For n, observed number of collisions, predicted p(n/2−1) or zero, and number of wrong-type collisions:
[[2,1,1,0],[3,0,0,0],[4,1,1,0],[5,0,0,0],[6,2,2,0],[7,0,0,0],[8,3,3,0],[9,0,0,0],[10,5,5,0],[11,0,0,0],[12,7,7,0],[13,0,0,0],[14,11,11,0],[15,0,0,0],[16,15,15,0],[17,0,0,0],[18,22,22,0],[19,0,0,0],[20,30,30,0],[21,0,0,0],[22,42,42,0],[23,0,0,0],[24,56,56,0],[25,0,0,0],[26,77,77,0],[27,0,0,0],[28,101,101,0],[29,0,0,0],[30,135,135,0],[31,0,0,0],[32,176,176,0],[33,0,0,0],[34,231,231,0],[35,0,0,0],[36,297,297,0]]
Every case agrees, including all 297 fibers at order 36.

## Three archive bridges
- [Dark tournaments and odd graphs via sign representation](https://github.com/eliottcassidy2000/math/commit/0fddd2f2ac689d426a784b8238c4ab828cdc0432): here the sign representation provides precisely one missing vertex-cycle bit, with every masked collision described.
- [July 1 even-graph equinumerosity distinction](https://github.com/eliottcassidy2000/math/commit/0bba07ed994812b650ab743a4a539ca5d3591230): automorphism sign rather than vertex degree parity is the relevant invariant, even though the remaining cycle sizes must be even.
- [March 6 penalty hierarchy and OCF-W duality](https://github.com/eliottcassidy2000/math/commit/d25eda247b2d489cea1c85fe15ec07736cfbbc50): one marked orbit factor produces the complete information repair in this new setting, not an undifferentiated spectral penalty.

This contrasts the unsigned graph and signed tournament versions of Hadamard's graded edge-orbit machinery. It does not identify the Burnside averages or solve an unrelated open problem.
