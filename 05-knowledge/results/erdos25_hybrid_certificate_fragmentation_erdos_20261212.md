# Erdős #25: a lower bound on hybrid certificate fragmentation

**Proved, restricted.** Arbitrarily small Haar width does not imply a bounded number of pieces certified by any mixture of bounded-mass screens, additive prime-residue budgets, and one cheap fractional divisor cover for the remainder. This remains false on a connected marked bank whose natural density exists and equals Haar width, for every legal delay assignment. The obstruction concerns how many certificates are needed, not the truth of unrestricted [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25).

The input is the unit row dual from [the earlier product construction](erdos25_unit_fiber_cover_late_screen_density_erdos_20261212.md). The new point is that its mass can be summed over prime-disjoint pieces even when the **proposed certificate pieces** mix, split or overlap those blocks. It prices [crossing-palette screens](erdos25_crossing_palette_self_bounding_cutoff_erdos_20261212.md), [Cauchy's almost-all clean witnesses](cauchy_crt_cutoff_tolerates_overloaded_marked_witnesses_20261212.md) when a fixed positive number is guaranteed, and [Lagrange's additive budgets](lagrange_erdos25_fractional_atom_cutoff_certificate_20261212.md) on a common scale.

## 1. Inequality for arbitrary repartitioning

A marked row \(r=(m,a)\) contains the atom \((p,a\bmod p)\) for every prime \(p\mid m\), and a divisor gate \(g=(d,b)\) if \(d\mid m,\ a\equiv b\bmod d\). A gate costs \(1/d\) per unit weight. Let there be \(M\) subbanks with pairwise disjoint prime supports, each carrying a probability measure \(\nu_i\) on its rows such that
\[
                   \nu_i\{r:g\subseteq r\}\le 1/d
\]
for every divisor gate, including \(d=1\). The full bank may contain additional rows with arbitrary mixed supports. Put \(\nu=\sum_{i=1}^M\nu_i\), a measure of mass \(M\) supported on the chosen subbanks.

Now an arbitrary part of the full bank may be certified by a screen \(E\), meaning that each of those rows contains at least one atom in \(E\). Its marked mass is \(\mu(E)=\sum_{(p,a)\in E}1/p\). More generally a piece has a score certificate with nonnegative weights \(v_{p,a}\) and threshold \(K>0\) if every row in that piece has \(\sum_{(p,a)\in r}v_{p,a}\ge K\); its normalized price is \(C(v,K)=K^{-1}\sum_{p,a}v_{p,a}/p\). A screen is the special case with weights 0 or 1 and threshold one. If \(q>0\) of a list of screens are guaranteed to be hit in every row (where \(q\) need not name which screens), the same bound applies with atom scores equal to the number of screens that use the atom and threshold \(q\), giving normalized price \(\sum_\ell\mu(E_\ell)/q\). We do not need to assume that the arithmetic cutoff theorem for such a piece holds: the necessary lower bound concerns the row certificate alone.

Cover the bank by any list of score-certified pieces and a remainder with a fractional divisor cover of cost \(C\). The pieces may overlap and may use the entire bank's prime pool; the remainder need not resemble the original blocks. Let \(w_1\) be the total weight on the modulus-one gate, and write \(C_j\) for the normalized price of each certified piece. Then
\[
                     \sum_j C_j\ \ge\ M(1-w_1)-(C-w_1).        \tag{1}
\]
In particular if \(C\le c<1\), the right side is at least \(M(1-c)\).

For every **nonunit** gate, at most one of the disjoint core subbanks can contain it. Thus \(\nu\{r:g\subseteq r\}\le1/d\) even though \(\nu\) has total mass \(M\). The modulus-one gate, in contrast, sees all \(M\) units. Integrating the score inequality shows that a piece of price \(C_j\) has \(\nu\)-mass at most \(C_j\), since its atom weights are nonnegative and averaged under \(\nu\) they cost at most their one-point Haar masses. Integrating the fractional cover of the remainder instead gives \(\nu(\text{remainder})\le Mw_1+(C-w_1)\); the same inequality follows directly by summing the constraint over remaining rows and extending the nonnegative gate counts to all rows. The sum of the piece masses and remainder mass is at least \(M\). These facts prove (1), with the weaker but convenient \(M(1-c)\) following from \(w_1\le C\le c\). More tightly, if \(w_1<1\), integrating the nonunit cover only on the remainder gives
\[
                    \nu(\text{remainder})\le (C-w_1)/(1-w_1).
\]
So for an **ordinary partition or union with a designated remainder**, as considered here, we actually get
\[
                         \sum_j C_j \ge M-\frac{C-w_1}{1-w_1}\ge M-C
                         \quad (C<1).                         \tag{2}
\]
Equation (1) is also valid for an additive hybrid certificate that permits scores and gate weights to cover the same row fractionally, without a designated remainder, provided the scores are normalized by their thresholds and all coefficients have been included in their prices. This distinguishes two natural notions of hybrid cover; applying (2) to a fractional hybrid would be unjustified.

Thus with a genuine remainder and \(r\) screened pieces of one requisite screen of mass at most \(L\) each, and \(s\) additive-budget pieces with gaps \(\eta_j\) (so \(C_j\le1-\eta_j\)), one necessarily has
\[
                         rL+\sum_{j=1}^s(1-\eta_j)\ge M-C.
\]
The bound is independent of how screens are clustered, reuse of residues within a piece, and how large the score thresholds are. Each additional certified piece has finite capacity even if it was designed after seeing all the rows.

## 2. Connected banks with arbitrarily small cutoff mass

For each core \(i\), choose \(k_i\ge3\) disjoint prime pools, disjoint also across different cores, with each pool's reciprocal mass \(\lambda\in[1,2]\). All primes can be required to exceed an arbitrary threshold, using divergence of prime reciprocals. Include every modulus obtained by choosing one prime from every pool of the core. Give each prime one coherent residue, for instance all marks \(0\) in odd cores and \(1\) in even cores, and use the induced CRT row. A probability measure on a core is obtained by choosing a prime from each pool independently with probability \(1/(p\lambda)\). A compatible gate fixing some of these primes then receives probability \(\prod 1/(p\lambda)\le1/d\); incompatible gates receive zero. Hence all the hypotheses of (1) and (2) hold. The core reciprocal row sum is \(\prod\lambda\ge1\).

By the [interleaved screen theorem](erdos25_interleaved_prime_screen_cutoff_erdos_20261212.md), the activated density of a core at every cutoff is at most \(C_0e^{-c_0 k_i}\) for absolute \(C_0,c_0>0\), without ordering its pools by scale. Choose the \(k_i\)'s so these bounds have summable total less than an arbitrarily small prescribed number. Connect the cores by adding one bridge row between each pair of consecutive cores: choose a marked prime from each, use their product as modulus, and keep the two induced marks. Force the core prime floors to increase fast enough that these bridge reciprocals also have summable arbitrarily small total. Each bridge is one CRT progression after its own clock, so at most \(X/d\) integers through \(X\) hit it. Bridges are distinct from each other and from all core rows. Each core's prime-row incidence graph is connected (distinct colors co-occur in some row), and the bridge rows connect these components. Thus the whole incidence graph is connected despite retaining the original disjoint-support mass as a test measure.

The countable union has natural density equal to unactivated Haar width: finite prefixes are eventually periodic and the discarded tail is uniformly bounded by the sum of its core and bridge prices. Density is positive because any single nonempty row already has positive density. The total reciprocal sum is infinite, and alternating marks prevent a common integer phase. With finitely many cores the same construction gives connected finite banks with arbitrarily small uniform cutoff width and arbitrary \(M\).

For fixed \(C<1\) and bounded \(L\), the required number of pieces is therefore at least linear in \(M\), and there is a linear upper bound by using one screened piece per core (single-pool mass at most two) and a cheap full-row cover for the bridges. Removing bridges is allowed but does not remove the price of the \(M\) cores. For the infinite version, pass to arbitrarily many cores whose prime supports are coprime to a fixed conditioning modulus \(Q\). In any fiber, their induced atom marks change by a CRT affine bijection and their unit duals and prices are unchanged. Thus no fixed finite list of bounded-price certified pieces and a divisor cover of price \(<1\) suffices even after conditioning on any fixed residue fiber. A countable, summably priced cutoff proof is still available here. The obstruction does not preclude adaptive decompositions whose number of pieces increases toward the tail.

## Exact replay and archive draws

Use the small two-color cores \((\{2,3\},\{5,7\})\), \((\{11,13\},\{17,19\})\), and \((\{23,29\},\{31,37\})\), with common core marks \(0,1,0\). The capacities are small, so the row test measure uses mass \(1/(pq)\) on a row of modulus \(pq\), giving a subunit mass on each core (the proof with total mass \(M\) replaced by the sum of core masses is identical for (1)). For all 4,096 subsets of the 12 atoms, compare the screen's captured row measure with its Haar mass. For mask \(B\), give atom index \(i=0,\ldots,11\) integer weight \(((B\mathbin{\gg}i)\mathbin{\mathrm{xor}}((3i+B)\mathbin{\gg}((i+2)\bmod7)))\bmod4\), and compare the score sublevel complement for thresholds 1 through 6 with normalized Haar price. For threshold 4 let the remainder omit screen- or score-captured rows. Cover it by the unit gate of weight \((B\bmod5)/5\) plus each remaining row's full gate with complementary weight. All 4,096 screen bounds, 24,576 additive bounds, 4,096 exact weighted remainder equalities, and 4,096 summed hybrid inequalities (1) hold by integer arithmetic with a common denominator. These check the price mechanism on literal primes; the full-unit example needs the larger reciprocal pools in the proof.

- [March cut and cycle projections](https://github.com/eliottcassidy2000/math/commit/be630f5abea23a15a40da59770474d9003958c43) show that a visible decomposition can fail if the two spaces share a kernel. Here separate the shared modulus-one gate explicitly; treating it as local to one support would give a false global inequality.
- [June covering-min ladder](https://github.com/eliottcassidy2000/math/commit/7a761989a9663b6ecf48b17d298b627eb39efead) distinguishes the covering value from an independently priced margin. Here the screen omission margin or additive cutoff exponent is not the same as the row mass a certificate can cover.
- [October fixed-degree center cutoff](https://github.com/eliottcassidy2000/math/commit/ffc1f691c818a25c7aaec6f82a3da8a88e05565c) distinguishes a rational counting law from a wiring classification. Here reciprocal-cheap rows can connect the incidence graph without removing its disjoint-core certificate obstruction.
