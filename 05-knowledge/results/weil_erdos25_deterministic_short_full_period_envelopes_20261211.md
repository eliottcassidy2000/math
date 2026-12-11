# Short periodic envelopes remove phase randomness and separation in a class of Erdős #25 slices

In the activated residue problem [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25), rule (m,a_m) kills n only when n>=m and n=a_m mod m. In the partial-translation model, split primes into frozen and translated ones and translate all the latter coordinates by a single phase z. The [separated-activation theorem](https://github.com/eliottcassidy2000/math/commit/fbbecba19ee786ae1a14b47b52bae07dd55aef63) needs only summable weak maximal charges, but its synchronization test uses the lcm of the entire earlier bank. In a different regime, a short **full** periodic envelope gives natural density uniformly for **every** phase, with no stage separation.

## Deterministic envelope test

Partition the rules into finite stages j of least modulus H_j. Suppose either the whole translated stage footprint, or just its least-modulus hits, has for each z a periodic majorant with integer period P_j and at most w_j P_j occupied residues. Both P_j and the upper bound w_j are independent of z; the actual residue set may depend on z. Assume
```
                      sum_j w_j (1+P_j/H_j) < infinity.
```
Then the activated killed set has natural density beta, its unactivated Haar union mass, uniformly over z. In particular its logarithmic density also exists. There is no ordering or separation requirement on the stage periods.

For X>=H_j, the periodic majorant contains at most w_j(X+P_j) integers up to X: all complete periods contribute exactly their occupied count, and even an incomplete period contributes at most one period's occupied count. For X<H_j, stage j cannot own any hit. Thus the normalized tail after stages 1,...,J is uniformly bounded by the tail of the displayed series. For a finite rule bank, translated unactivated footprints have the same Haar mass by translation in the full profinite product. Its activated counts differ from those on the full periodic bank only below a fixed last activation, and converge uniformly in z. If the first J stages are finite, apply this directly; for the present criterion we need only finite stages. Their Haar masses tend increasingly to beta. Least-modulus ownership causes no extra loss: if an integer has any active containing rule then its least-modulus containing rule is active too. This proves the claimed uniform limit.

The quantitative ingredient is the numerator w_j P_j, not P_j alone. P_j is the period of the envelope, not the lcm of the individual rules and not merely the frozen period.

## A primitive example with divergent raw mass and no periodic-entropy regrouping

Adapt the separated paper's cylinder example, but use much heavier private pools and choose activation in the presence of very large previous lcms.

1. Freeze only 2. Choose disjoint 3-adic cylinders C_j of measures v_j=3^(-e_j), comparable to a small constant times 1/((j+2)log²(j+2)). Choose the powers of 1/3 nonincreasing. Their total is less than 1/2, so at each depth an unoccupied cylinder is available. Then sum v_j converges, but sum v_j log(1/v_j) diverges.
2. Choose a strictly increasing frozen power A_j of 2. At each one of its A_j residue rows c, choose a finite pool of private odd primes q other than 3 with sum_{q in pool} 1/q >= 1/v_j. Take the rules m=A_j 3^e_j q with residues c, the prescribed C_j residue, and 0 modulo q. All primes are private globally. Thus moduli are distinct and primitive under divisibility. The sum of reciprocal moduli in each stage is at least one. Its Haar width beta_j satisfies (1-e^(-1))v_j <= beta_j <= v_j by independence within a fixed row. Distinct stages have disjoint footprints, including after translation.
3. The envelope is simply C_j after translating its 3-adic coordinate. Its full integer period is P_j=3^e_j, no matter how large A_j or the private pools are. Since H_j>=P_j, the deterministic test applies. This covers every phase, including no translation at all.

**Optional explicit choice defeating the lcm test as well.** Let L_j be the largest modulus through stage j, and Q_j their lcm. For j>=2 choose A_j in [L_(j-1)^2,2L_(j-1)^2). Arrange the previous L to be at least both 3^e_j and log(1/v_j) (the entire width sequence is specified in advance). In one row include a designated prime between L_(j-1) and 2L_(j-1), and choose all other private primes larger. Thus L_(j-1)<H_j<=4L_(j-1)^4. After assembling all row pools, append twelve further private primes to one row, choosing one in each of twelve successive dyadic intervals starting at arbitrarily large R. This is possible by Bertrand's postulate. Taking R>=(A_j 3^e_j)^4 and above the previous pool primes makes L_j<=2^12 R^(5/4), while Q_j>=R^12>L_j^8 for large R. This choice simultaneously ensures the preliminary lower bounds on L_j for the next stage. Hence neither the preceding-lcm natural criterion Q_(j-1)=o(H_j), nor its logarithmic form, holds. The deterministic proof never needs either.

**Strictness against regrouping.** This example also defeats any summable periodic-envelope entropy over bundles of the type in the [joint maximal theorem](https://github.com/eliottcassidy2000/math/commit/36d5771349eab4ff35d62aca1f3d3a072845ed7e). For a bundle B, let beta_(B,j) be the Haar mass of its least-modulus hits from stage j. Its envelope width w_B is at least their sum beta_B. The frozen bundle period A_B is divisible by each frozen period it includes, so there is a finite latest stage k. Use the charge delta_B=w_B A_B/min(A_B,H_B) and capped entropy Phi as in that theorem.

- A single-stage bundle in stage j satisfies beta_B<=v_j and Phi(delta_B)>=beta_B log(1/v_j).
- A multistage bundle with latest stage k has H_B<=L_(k-1) and A_B>=A_k. Hence delta_B>=beta_B log(1/v_k)>=sum_j beta_(B,j) log(1/v_j) by the growth of A_k and monotonicity of widths. For delta_B<1 the entropy is at least this value.

If infinitely many bundles have delta_B>=1, their entropies already diverge. Otherwise discarding those finitely many bundles removes only finitely many stages' contributions. The remaining lower bound diverges because its sum over B is sum_j beta_j log(1/v_j). Thus short periods in the **integer envelope** can matter even when every decomposition based on the frozen periods pays divergent entropy.

This does not show that arbitrary residues admit useful periodic envelopes. In particular, it does not settle Erdős #25 or replace the random maximal inequality for envelopes with infinite translated period.

Archive cues: [the forbidden-residue timeline](https://github.com/eliottcassidy2000/math/commit/003d961d87e7aae66c8743556b72e92b6e850640) suggests retaining the activation boundary before expanding a full period; [cyclic-parent ownership](https://github.com/eliottcassidy2000/math/commit/3bf1a002c94759245c7e451acc6bbdedb27b4c5c) suggests charging a new hit once; [the maximal-pole atlas](https://github.com/eliottcassidy2000/math/commit/f31ff3219179925dc8ef58be3929d7a2d24c615c) suggests working with the intrinsic periodic chart rather than its large embedding.
