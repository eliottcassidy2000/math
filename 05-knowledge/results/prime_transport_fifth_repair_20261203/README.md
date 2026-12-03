# Sorted prime transport, fifth-power measurements and marked tournament repairs

**OPEN.** For primes \(p\equiv1\pmod5\), let a split prime mean one satisfying \(p\mid F_{(p-1)/5}\). Write \(s_i\) for the increasing split primes with four copies each, and \(n_i\) for the other eligible primes in increasing order. Convergence of \(E_\sigma=\sum_i|s_i^{-\sigma}-n_i^{-\sigma}|\) for every \(\sigma>1/2\) is equivalent to GRH for the single golden Hecke factor \(L=\zeta_{\mathbb Q[x]/(x^5-5x^3+5x-3)}/\zeta\). Sorted pairs have exactly \(|D(t)|\) crossings at every cut, where \(D(t)=4\pi_{\rm split}(t)-\pi_{\rm nonsplit}(t)\). The missing bound is on the absolute size of this discrepancy across norms. [Inherited transport theorem](../growing_abc_prime_repair_20261203/TRANSPORT.md)

## What the prime measurements determine

**PROVED for this Hecke factor.** For the centered smoothed prime-power sum \(R\), write \(a=j^5,b=(j+1)^5\) and
\[
 B_j=\frac{R(b)-R(a)}{2(a^{-1/2}-b^{-1/2})}-1 .
\]
The subtraction of one records the prime-square term. GRH for this factor holds if and only if \(\sup_{J\ge1}\sum_{J\le j<2J}|B_j|/j<\infty\). Real fifth differences also approximate the actual crossing counts in dyadic RMS when the prime powers with bases at most \(\sqrt t\) are supplied. If GRH holds, the optimal cost satisfies \(E_{1/2+\tau}\sim(M/2)\log(1/\tau)\), where \(M\) is the mean in log norm of the absolute normalized readings. [Samples, RMS error and boundary law](FIFTH.md)

**PROVED for every fixed power.** Even a single one-sided square-root-scale upper bound on accumulated signed smoothed readings along \(j^k\) implies GRH for this factor, for any fixed positive integer \(k\). Subtracting the exact cell mean gains a full relative mesh power in the signed Mellin error. An off-line zero sufficiently close to the rightmost zero line would therefore remain visible. The same reasoning gives an exact positive-sample convergence abscissa on irregular meshes with a uniform power saving in their relative gaps. [Rightmost-zero argument](MESH.md)

**PROVED obstruction on the actual prime locations, with synthetic signs.** For every \(0\le\mu<4/5\) there are two assignments with identical per-cell growing ABC histograms and \(B_j\to0\) in both. One has uniformly bounded crossings. The other's sorted transport has abscissa \(4/5-\mu\). It can diverge above one half even with polynomially growing memory and all the local Frobenius power identities. Four consecutive groups in one ABC record cancel three moments, leaving a signed excursion between consecutive fifth powers. Under the local power rules alone the sharp universal exponent from the fifth readings is 4/5. A square-root-spaced norm grid would suffice down to one half if its corresponding positive readings could be bounded. The true field's global Hecke analytic properties are additional hypotheses. [Construction and proof](SYNTHETIC.md)

**PROVED and FINITE-EXACT for the true colors.** At one million the globally sorted matching needs 28 units crossing the cut. Requiring the same three incoming ABC counters and 21 further letters raises the minimum to 2,232. Any complete matching that demands at least \(cP^\mu\) common letters at its larger prime \(P\) has cost \(\gg 1/\tau\) at \(\sigma=\mu+\tau\). A single exact real fifth increment encodes all eligible split decisions below its upper endpoint; the inverse is unstable. [Prime sieve, norm spacing and readout precision](ABC.md)

## What survives the tournament moves

**PROVED and FINITE-EXACT.** The original 91-site board admits a 26-flip repair from 458761 to 458773 with its five specified labels and a unit directed pentagon gain. The minimum is 26 within the documented family of relabelled terminal cores and transitive suffixes. A separate five-port construction gives \(p_k-2\to p_k\) and \(7p_k-14\to7p_k-12\to7p_k\) for every \(k\ge1\), with \(p_k=160\cdot2^k+153\). The upper final repair needs six physical flips on the three marked prime examples \(k=4,10,27\). All five Pollock rows agree with each ordinary target at the recorded endpoints. An additional proportional right port gives \(7p-12e\to7p\) for \(p=49(h+R)-13e\) on every left rooted profile. Coverage of all eligible prescribed prime heights remains open. [Physical 26-flip witness](COLLATZ.md) · [Port profiles, examples and limitations](REPAIR.md)

**PROVED and FINITE-EXACT.** The shortcut Collatz branches modulo five generate the same affine group of twenty elements. On the orbit of 27, step 27 at 251 gives the first return to the step-one affine map. Across *all* length-\(k\) parity words the signed trace is \(1+(-1)^kL_k\), of order \(\varphi^k\), greater than square root in the number of words. At length 27 the sum is −439,203. The finite group alone cannot promote the prime transport criterion to arbitrary infinite-order Hecke characters. [Parity cylinders and the golden eigenvalue](COLLATZ.md) · [Representation and field-scope tests](SCOPE.md)

The inherited one-return-arc join and exact rank-order pairing supplied the starting mechanisms. The earlier abstract fifth-mesh pole, the two-flip core with the wrong physical root, and the same-sign deficit separated by an ABC refinement supply hostile controls. Keeping the root's path response and the affine action on all five addresses exposes information lost in the Hamiltonian count or in a single residue. The [prefix Hall criterion](../grh_prefix_hall_signed_metagraph_20261203/README.md) reads an ordered signed prefix once it is supplied; the synthetic construction tests the prior question of recovering such prefixes from the available observations. [THM-4866, one-return-arc join](../../../01-canon/theorems/THM-4866-single-cycle-floor-bottom-band-uniquely-hamiltonian-one-arc-lorentzian-joins-and-crevasses.md)

Run the following in this directory with Python 3 and Python-FLINT. Each script names the finite universe it tests; the infinite statements use the proofs linked above.

```sh
python3 -B fifth_crossings.py
python3 -B abc_crossings.py
python3 -B synthetic_cells.py
python3 -B repair_distance.py
python3 -B repair_family.py
python3 -B collatz_group.py
```
