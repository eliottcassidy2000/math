# Fourth powers read the Collatz address, not its orientation

## 1. Rebuild the mod-12 packets with polynomial readings

Write \(T_\varepsilon(x)=x/2\) on evens and \((3x+\varepsilon)/2\) on odds, with \(\varepsilon=\pm1\). The [earlier mod-12 packet](MOD12-PACKETS-48-648-VALUATION-CARRY.md) is best read in the product of signed mod-3 rows and four dyadic slots. The two unit quadruples are \(4,8\); the two unit exact doubles are \(10,2\); the zero row contains \(0,6\) as well as \(3,9\), the odd inputs divisible by three. The zero row is not disposable at the start (27 is there), but no odd shortcut lands on it.

Define \(U(x)=(x^3-x)/6=\binom{x+1}{3}\). On even \(x\) we have \(U(x)\equiv x/2\bmod4\): the factor \((x^2-1)/3\) is 1 mod 4 in the 2-adic units. On odd \(x\), \(x(x-1)(x+1)\) is divisible by 24 and \(U(x)\equiv0\bmod4\). So:
- \(x^4\bmod12\) gives parity and whether 3 divides \(x\). Its four outputs \(0,1,4,9\) are CRT idempotents, i.e. each component mod 4 and mod 3 is 0 or 1.
- \(U(x)\bmod2\) tells which even inputs are exact doubles rather than multiples of four. On the even branch \(U(x)\bmod4\) recovers the landing modulo 4 outright.
- On odd inputs the missing dyadic bit is \((x-1)/2\bmod2\), equivalently the orientation bit \(x=+1\) or \(-1\bmod4\). Put this with the signed row \(x\bmod3\), not just its zero test, and these readings recover the entire mod-12 packet.

The largest universal modulus on which the fourth-power image is idempotent is 240. Mod \(16,3,5\) the readings are exactly 0 or 1 according as the corresponding prime divides \(x\) or not. No other prime can divide a universal modulus: units would all have fourth power 1, forcing \(p-1\mid4\). The exponents are sharp since even \(x=2\) makes \(v_2(x^8-x^4)=4\) and \(v_3=v_5=1\). Thus these eight idempotent values encode support at 2,3,5, not multiplicities and not unit orientation. This is an exact scope for a fourth-power local projection; it also explains the earlier modulo-16 fourth-power summand filter.

## 2. A sharp positive “fourth powers suffice” theorem

For odd integers \(x,y\), exactly one of \(x-y,x+y\) is divisible by four and the other has 2-adic valuation 1. Also \(x^2+y^2\) has valuation 1. For \(k\ge2\), factoring the difference of fourth powers gives
\[
x^4\equiv y^4\bmod 2^{k+2}
\quad\Longleftrightarrow\quad x\equiv \pm y\bmod 2^k.
\]
Equality of the integers is understood in the usual zero-difference sense. Thus the fourth power reads the signless odd address exactly. Mark \(x\bmod4\) to recover its direction, and mark \(x\bmod3\) to recover the signed mod-3 row independently. The extra precision of two bits is sharp for recovering an odd address at \(k\ge3\) even with the orientation bit: \(y=x+2^{k-1}\) agrees at precision \(2^{k+1}\) but not at precision \(2^{k+2}\). In the modulo-\(2^k\) shortcut address, successive parity bits form a bijection with the \(k\)-bit words, as proved in the mod-12 packet note. Hence the oriented fourth-power reading predicts the next \(k\) decisions. Unoriented, it determines the **unordered pair** of plus/minus parity words, because \(T_{-\varepsilon}(-x)=-T_\varepsilon(x)\), not which word belongs to which dynamics.

For arbitrary positive \(x\), the **sharp worst-case precision is \(L=4k-3\)**: \(x^4\bmod2^L\) determines \(x\bmod2^k\) up to sign, and the mod-4 orientation of the odd part restores direction. If \(x^4\equiv0\bmod2^L\), then \(v_2(x)\ge k\), so the residue is 0. Otherwise \(v_2(x^4)/4=a<k\) is exact; divide out \(2^{4a}\) and apply the odd result for \(k-a\ge3\), since \(L-4a=4(k-a)-3\ge(k-a)+2\). At \(k-a=1,2\) the unsigned odd residue is unique and direction resolves it. Sharpness: \(2^{k-1}\) and \(2^k\) have the same odd part and agree at fourth-power precision \(4k-4\), but give different \(k\)-bit residues. Neither theorem says a bounded precision controls an unbounded orbit.

## 3. What the two-step base-four table actually transports

For \(x=4y+r\) the two shortcuts give
\[
\begin{array}{c|cccc}
r&0&1&2&3\\
T_+^2&y&3y+1&3y+2&9y+8\\
T_-^2&y&9y+1&3y+1&3y+2
\end{array}
\]
The two mixed words \(10,01\) have the same slope \(3/4\), so when matching **output** rather than time order, cyclically shift \(1\mapsto2\mapsto3\mapsto1\) on the minus input. Both \(3y+\cdot\) rows now match exactly as does the halving row, leaving the single residual **7** on the \(9y+\cdot\) row. On the mixed arrows this permutes the two time orders. It is not the same as the exact sign-negation conjugacy on binary addresses. If the source's mod-3 row must also stay fixed, the shifted minus input must change \(y\) by \(-1\bmod3\); the mixed rows then miss by at least 3 and the \(9y\) row by at least 11 (take change \(2\)). This quantifies what the tempting quotient was forgetting.

Two consecutive odd shortcuts have multiplier \(9/4\). In a four-step packet two odd shortcuts in slots \(i<j\) (starting at zero) yield \((9x+\varepsilon(3\cdot2^i+2^j))/16\). The six additive registers are \(5,7,10,11,14,20\). The common slope does not recover time order. For each fixed sign, \(k\) base-four input cells recover exactly \(2k\) parity decisions; adding the signed row gives modulus \(3\cdot4^k\), recovering 48 at \(k=2\). At the left boundary for odd starts, the previous valuation-carry note gives real positive witnesses for arbitrarily many prescribed steps, not one positive witness carrying forever.

## 4. The cubic correction is the sum of the digit tetrahedra

With decimal digits \(d_i\), let \(S(n)=\sum d_i\), \(D(n)=\sum d_i^3\). Then
\[
D(n)=S(n)+6\sum_i\binom{d_i+1}{3},
\qquad
D(n)-S(n)\equiv3\sum_{d_i\ {\rm even}} d_i\bmod24.
\]
This is exact for all integers \(n\ge0\), not just primes. The second formula uses the same \(U(x)\bmod4\) as the even Collatz arcs. The parity of the tetrahedral correction counts digits 2 and 6. The largest universal modulus for \(D(n)\equiv n\) is 3: a radix shift \(n=10\) forces the modulus to divide 9, and the digit 2 forces it to divide 6. For base \(b\), the answer is \(\gcd(b-1,6)\), with the base-two case trivial. In decimal, cubing has a genuine mod-3 invariant, not a mod-9 invariant. The [earlier cycle census](BOW-TIE-PETERSEN-FERMAT-AND-NINE-CUBE-BASINS.md) has nine positive attractors with fifteen periodic points; all nonfixed cycles have residue 1 mod 3.

For 27 the digit readings are \(U(2)=1\) (an exact double) and \(U(7)=56\) (odd, with \(7^2-1=48\)). They add to 57, so \(D(27)=9+6\cdot57=351=3^3\cdot13\), and \(D(351)=153\) is fixed. In contrast, \(27^3-27=9\cdot2184\). The same cubic finite difference gives either the local 56+1 digit budget or the whole-number prime packet, depending on when the decimal positions are folded. This is not transport of the Collatz orbit.

## 5. Prime exponents have a true quartic quotient, but packet legality needs more

Every integer has a unique \(a_1a_2^2a_3^3d^4\) presentation with squarefree pairwise coprime \(a_i\); \(d\) may share primes with them. Read it as prime exponents in groups of two binary digits: \(p\) is the 1 channel, \(p^3\) the 3 channel, and \(p^2qr\) has one 2-channel anchor and two distinct 1-channel satellites. This is a micro/macro decomposition, not the claim that residual packet legality is fixed by exponents mod 4.

The [anchored packet note](../anchored_prime_patterns_2184_reversal_1089_20261205/README.md) proves \(N^s\) for \(N=p^3qru\) (four distinct primes) admits a pure \(p^2qr\)-type packing exactly at even \(s\), when every packet uses anchor \(p\) and the three satellite pairs occur equally often. **New odd-exponent repair:** with fourth-size packets and single primes, exactly two singles are necessary and sufficient at every odd \(s\); the number of optimal unordered packings is 3 at \(s=1\), and 9 at every odd \(s\ge3\). Proof: total multiplicity \(6s\) forces at least two singles. There are \((3s-1)/2\) mixed blocks at optimum, so they can hold at most \(3s-1\) copies of \(p\). Either all are centered at \(p\), leaving \(p\) and exactly one of the three satellites (3 choices; the three pair multiplicities are forced); or exactly one block is not centered at \(p\) and contains \(p\) as a satellite, leaving two copies of \(p\). The off-center block has six possibilities (its center and the other satellite), and the remaining three satellite degrees \(s-2,s-1,s\) have a unique triangle multigraph solution for odd \(s\ge3\). At \(s=1\) that case is impossible. With cubic packets allowed too, **every** \(s\ge2\) takes zero singles: \(N^2\) packs into fourth-size packets, \(N^3\) into pure prime cubes, and \(s\) is a nonnegative combination of 2 and 3. At \(s=1\) a pure cube plus mixed packet solution is impossible by slot total and individual multiplicities. For the actual \(N=2184\), this makes \(2184\) and its square a sharp small demonstration, while the odd-exponent deficit survives arbitrarily far if cubes are prohibited.

## Archive map: don't conflate the different meanings of “four”

- June [second binary digit of tournament path count](https://github.com/eliottcassidy2000/math/blob/3c3a18ed2781b76446a3ef83ba88103252eec476/01-canon/theorems/THM-478-digit-one-degree-law.md): mod 4 keeps odd-cycle parity, not all higher digits.
- August [quartic Keller normal strips](https://github.com/eliottcassidy2000/math/blob/15d57aa3807d1a4dec32156063b4fb816cdacc17/01-canon/theorems/THM-3867-quartic-normal-strip-keller-pairs-are-automorphisms.md) and [quartic Johnson augmentation transfer](https://github.com/eliottcassidy2000/math/commit/0f6d3c1f82f53836af99180aa0a31df0791c5b01): transverse degree cap and tournament response, not a general polynomial-degree cutoff.
- September [scale, fourth powers, exponent exchange](../seam_power_coordinates_20260925.md) and [the 63 exception](../collatz_mod6_20260917_zsigmondy_triad.md); October [paired prime rows](../paired_prime_collatz_20261003.md), [quartic summand budget](../session78_fourth_power_aliquot_20261027/FOURTH_POWERS.md) and [Eisenstein quartic obstruction](https://github.com/eliottcassidy2000/math/commit/06ca4c5d482b019bde5a1bbc54450a327558cf06). The integer sum-of-powers budget already distinguishes a residue exclusion at 37 from a quotient exclusion at 50.
- November [four literal switches and the marked-cycle response](../fourth_simplex_parity_cube_and_matching_response_20261126/README.md), [Hurwitz and octavian shell powers](../quaternion_octonion_power_shells_20261130/README.md): a quartic average can vanish while its quadratic reading (eighth powers) retains real information.
- December [fourth-power 21→63 graph lift](../zsigmondy_quartic_tetrahedral_63_20261201/README.md), [order-19 hexagon chart](../hexagon_twelve_nineteen_20261201/README.md), [synchronized sevenfold counts](../chanpak_prime_seven_torus_20261201/README.md), and [sharp analytic sampling](../fourth_power_sampling_and_counterexamples_20261203/README.md): the last sees all poles to the right of \(1/2\) under its variation hypotheses, while fifth power can hide a pole at \(3/5\). It samples the entire weighted accumulation, not prime fourth powers only, and does not supply the needed signed prime estimate. See [Holtz's original paper](https://arxiv.org/abs/2612.03144).

The shared design rule is to specify what the quotient observes and what extra coordinate makes it reversible on that task. The explicit recovery above retains orientation, valuation depth, and the signed ternary row; the packet grammar retains named satellite multiplicities. No claim is made that all higher powers, digits, or continuation states are dispensable.
