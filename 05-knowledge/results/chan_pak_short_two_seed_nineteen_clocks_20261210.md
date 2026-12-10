# Nineteen simultaneous graft clocks with only three or four starting vertices

December 10, 2026.

**Theorem.** Use the literal [S225 four-vertex graft](session225_graft_recovery_20261108/PROOF.md), iterated from the source of a transitive triple or quadruple. The two families together realize every simultaneous finite congruence cylinder at
\[
 2,3,5,37,41,53,509,653,691,1031,1283,1579,1811,1831,131,433,563,383,479,
\]
with an odd prescription at 2. Each cylinder has infinitely many strong witnesses. The choice of seed depends only on the requested odd count mod 64: use the quadruple at 13 or 33, the triple otherwise. If fewer than six dyadic bits are requested, choose any odd extension to six bits.

This strengthens the [two fixed seeds by CRT](chan_pak_fixed_two_seed_nineteen_clocks_20261210.md). The suffix contribution is now zero or **one** vertex, not a large fixed CRT period. The replacement is to compare bad phases in **output coordinates**, separately for each seed, instead of requiring the two seeds to induce the same time address.

## Proof

The seed vectors are \(x_k=(1,0,4\cdot2^k,1)^\top\), \(k=0,1\). For odd \(p\), if \(K^t=I\bmod p\), a time phase has unit slope when \(e_1((K^t-I)/p)K^jx_k\not\equiv0\bmod p\). The step from \(t\) to \(tp^{v-1}\) adds a nonzero multiple of \(p^v\bmod p^{v+1}\), by binomial expansion; hence unit slope lifts any base output to any higher digit. The replay checks each period \(t\) and that the overlap with all earlier time moduli divides the partition size \(g\), including all earlier prime powers. It also checks that \(p\) is new to that earlier support. Thus a regular phase among \(j=a+gs\) can refine any compatible old progression, by generalized CRT.

Both seeds pass every regular base phase at \(3,5,37,41,53,131,433,563\) separately. The largest search lengths at \(131,433,563\) are \(1597,5877,7943\) for the triple and \(1524,6248,8384\) for the quadruple. At \(509,653,691,1031,1283,1579,1811,1831\), use [Cauchy's Gauss bound](https://github.com/eliottcassidy2000/math/commit/724107017dde75e1814b0a2d2629bde34852393c), which applies to every nonzero seed mod \(p\); our two seeds are both nonzero.

For \(p=383,479\), let \(n=(p-1)/2\), respectively 191 and 239. The return \(K^{t/n}\) is the scalar \(64\) or \(4\) mod \(p\), respectively, of order \(n\), and \(g\mid t/n\). Multiplying by it preserves the phase and unit slope while acting transitively on each of the two nonzero square classes. It is therefore enough to find one regular witness in each of three buckets: zero, square, nonsquare. With up to 4600 positions per stripe, all nonzero buckets pass. The only uncertified zero buckets are:

| seed | p | number of uncertified stripes | all those stripes translated into the seed's output mod 64 |
|---|---:|---:|---:|
| transitive triple | 383 | 20 | 33 |
| transitive triple | 479 | 4 | 13 |
| transitive quadruple | 383 | 19 | 5 |
| transitive quadruple | 479 | 4 | 25 |

This table uses only positive certificates outside the listed output classes; it does not need an impossibility proof inside any listed stripe.

For the translation and the dyadic lift, the characteristic polynomial splits over \(\mathbb Z_2\) as a unit cubic and a nonunit linear factor: mod 2 their factors are \((X+1)^3\) and \(X\), coprime, and the linear root has valuation 3 since \(\det K=-8\). At \(j\ge32\) that component is invisible modulo 128. On the unit cubic \(K^4=I\bmod2\), hence \(K^{16}=I\bmod8\). For each seed the replay checks that depths \(a=32,\ldots,47\) cover every odd residue mod 32, the stride-16 first difference equals 32 mod 64, and the second difference vanishes mod 128. Normalize each unit-branch output difference from its start by 32. The first binomial term has odd coefficient, the second contributes only even coefficients after division by 32 (including the denominator 2), and for \(r\ge3\) the coefficient bound after normalization is \(3r-5-v_2(r!)\ge 2\). Thus the resulting polynomial series has odd linear term and even higher coefficients; it is an isometry of \(\mathbb Z_2\) onto itself. Lifting on the unit summand determines the right time progression, and choosing sufficiently large \(j\) on it makes the nonunit summand invisible at the requested precision. In particular, the dyadic output mod 64 uniquely fixes \(j\bmod32\) on each seed, though the dictionaries need not be identical.

Choose the seed before lifting any clocks. For the triple, the only possible bad outputs mod 64 are 13 and 33. At those two outputs choose the quadruple, whose bad outputs mod 64 are disjoint. The overlap partitions for 383 and 479 both contain mod 32, so the earlier dyadic condition excludes every uncertified stripe for the chosen seed. Then every later prime-power lift succeeds inside the actual common time progression, regardless of how the older odd clocks refined it. Take any sufficiently large positive member of that progression. The source-rooted seeds meet the reachability hypothesis of the literal graft theorem, so all positive-depth outputs are strong tournaments.

The useful compression rule is general: if local failures project into disjoint sets of a **shared target observation**, the selector does not need the seeds to agree on how that observation is implemented internally. Here the shared observation is the target's six low bits, not the address of the graft time. This gives a much smaller physical selector for congruences, not an absolute-integer selector: the two fixed graft rays still have only \(O(\log X)\) distinct values up to \(X\).

Replay: `node chan_pak_short_two_seed_nineteen_clocks_20261210.js`.
