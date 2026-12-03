# Five Frobenius addresses and the signed Fibonacci-prime sum

For rational primes \(p\equiv1\pmod5\), assign weight \(+4\) when \(p\mid F_{(p-1)/5}\), and \(-1\) otherwise. Write \(S(X)\) for the sum of these weights times \(\log p\) through \(X\).

**PROVED with a validated numerical certificate in this packet.** The original prime sum has square-root excursions of both signs:
\[
 \liminf_{X\to\infty}\frac{S(X)}{\sqrt X}<-2.0845,\qquad
 \limsup_{X\to\infty}\frac{S(X)}{\sqrt X}>0.0845 .
\]
The prime-square term in the full logarithmic derivative is \(+\sqrt X+o(\sqrt X)\). Subtracting it centers the prime-only explicit formula at \(-\sqrt X\). Three critical-line zeros suffice to force excursions past zero. The proof excludes zeros at the pairwise differences of their six signed ordinates, with rigorous enclosures. **OPEN.** Either one-sided \(O_\epsilon(X^{1/2+\epsilon})\) bound for every positive \(\epsilon\) would prove GRH for the associated order-five Hecke character over \(\mathbb Q(\zeta_5)\). [Analytic proof, sources and certificates](PRIME.md)

| Construction | Result | Information needed for the next step |
|---|---|---|
| Summand and multiplicand partners at fixed output | On the projective line two steps at 5 are conjugate to one at 9. A marked five-vertex tournament gives exactly the arithmetic trace at every eligible prime, including 11 and 211. | The projective map is calculated anew in each prime field. [Operand maps, negative Collatz and half-lattice triangles](OPERANDS.md) |
| Five-vertex tournament blocks | The global converse-pair maximum gives an exact polynomial enumerating recursive mirror defects. At sizes 7, 8 and 9 precisely 4, 12 and 48 classes admit one 5-cycle fixing the rest. Their self-converse counts are 2, 0 and 8. | A marked generator distinguishes four different orientations per subgroup-marked class. [Recursion, census and the MRB factorial](FIVE.md) |
| Nonbipartite Petersen connections | On a 125-vertex graph every quotient square lifts to a 20-cycle. The trace over the \(F_{4k+2}\) admissible length-\(4k\) Zeckendorf words equals \(3k+4\). The integer discrepancy 15 across four squares is invisible modulo five. Under further Petersen lifts the golden eigenmodes persist, and selected descendant pentagon counts differ by exactly one at every depth. | A bound for complete graph-word families leaves the sampling by actual primes to be determined. [Construction, Hoffman–Singleton, Latin and magic-square checks](COVERS.md) |
| Four physical arc flips with five tetrahedral rows | At both requested Fermat steps the starting and final states satisfy \(H=2S+1\) for their own marked score. One cut and one row residue recover every intermediate mask. The sevenfold endpoint defect is 12. | The cut decoder uses the labelled host. The general criterion tests a supplied set of exchanges. [Hosts, cuts and generalization](SWITCH.md) |
| Fixed ABC windows and counter residues | Within every eligible positive-density record the Fibonacci-zero fraction is \(1/5\). Some primes have the same seven consecutive letters, progression modulo 200 and three counter residues but opposite arithmetic decisions. | Growing state or arithmetic input lies beyond the obstruction. [Prime pairs and density proof](PRIME.md) |

The inherited mechanisms are the [golden quintic Hecke character](../golden_quintic_recursive_colors_20261203/HECKE-BRIDGE.md), the [global order-five extremum](../five_thresholds_hoffman_singleton_20261124/README.md) and the [Fermat flips](../five_site_fermat_lifts_20261203/LIFTS.md). The hostile example for using congruences alone is the older [full congruence clock of sparse absolute height](../chanpak_mrb_leech_clock_20261114/README.md). The tests here retain five-address permutations, exact integer marks, and prime norms separately. These are session research results with replayable certificates.

## Reproduction

Run in this directory. The two analytic interval checks require Python-FLINT. The independent ordinary-tournament census uses nauty's `gentourng` and a C++17 compiler. Enable Python assertions for the prime and switch checks.

```sh
python3 -B prime_certificate.py --bracket
python3 -B prime_excursions.py
python3 -B -O verify_operands.py
python3 -B -O verify_covers.py
python3 -B switch_certificate.py
python3 -B ../five_site_fermat_lifts_20261203/lift_check.py
c++ -std=c++17 -O2 verify_five_supports.cpp -o /tmp/gprime-five-supports
for n in 7 8 9; do gentourng -q "$n" | /tmp/gprime-five-supports "$n"; done
```
