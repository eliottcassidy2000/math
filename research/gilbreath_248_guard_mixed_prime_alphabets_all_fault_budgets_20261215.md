# One witness distribution prices mixed-prime modular guard verification

**PROVED for the supplied 248-gap envelope.** [Euclid's quinary bank](https://github.com/eliottcassidy2000/math/commit/8c69f7e814bbc78d0e46e9093e98d5ca38f14d72) attains the five-residue price, including when binary probes are allowed. [Lagrange's ternary result](https://github.com/eliottcassidy2000/math/commit/3e0535f1598adb19454061ed33ed206e20488219) uses one witness set for moduli two and three. The lower bound for a **single bank mixing all three prime moduli 2,3,5** is still exactly the quinary cost, for every fault distance D. The lower bound permits arbitrary linear weights, even on the nuisance coordinates, not just the exhibited positive contiguous probes.

Use divided deficits (a,b,c,d,e,f) at (+16,+17,+40,+41,+42,+98). The [exact projected failure condition](https://github.com/eliottcassidy2000/math/commit/12fc27b4227dedf90da38d60351ba219e3588aa3) is f=1, or a=b=1, or c≥5 and d=5 and e=6. This is an existential projection for the combined envelope: only these projected tuples can fail, while success on one projected tuple must be universal to certify the supplied guard. We are verifying the actual passing report against failing completions; no correct classification is required for other passing completions.

## One distribution for all three probe moduli

Give probability 1/6 to the particular failing row
```
(a,b,c,d,e,f) = (0,0,5,5,6,0),
```
the checked deep failure, with every unlisted height actual. Give probability 5/6 to satellite failures with a=b=0, f=1 and c,d independent uniform on {0,…,5}. Draw e independently from {0,1,2,3,4,5,6} with masses
```
(1,2,3,3,3,2,1)/15.
```
Keep all nuisance coordinates actual in every example. Every satellite sample really fails, because the +98 descent at relative depth one uses just +97 and +98, which are 6 and 0 here. Its height is 6 irrespective of the three deep coordinates. The [concrete guard replay](https://github.com/eliottcassidy2000/math/blob/ad48f2531fc49c019ed5c032ac585e982c423bf3/04-computation/gilbreath_quinary_guard_projective_witnesses_20261215.cjs) checks the projected failure table and pinned deep input against the folded strip; the [small distribution replay](https://github.com/eliottcassidy2000/math/blob/3079d2bdbb8f4dbaafce5499fcee1060a22b8128/04-computation/gilbreath_guard_mixed_prime_witness_distribution_20261215.cjs) checks all coefficient choices for these prime alphabets.

Every centered modular reply agrees with the actual zero reply on at least 1/6 of this distribution:
- **Mod 5.** If the e coefficient is zero, the deep failure is invisible, since its only nonzero divided deficit mod 5 is at e. Otherwise e is exactly uniform mod 5 in the satellite component and independent of the other deficits, so this component supplies (5/6)/5=1/6 common replies.
- **Mod 3.** If all deeper coefficients vanish, the deep failure is invisible. Otherwise each of c,d,e is independently uniform mod 3, so the satellite component supplies (5/6)/3 common replies.
- **Mod 2.** Again, vanishing deeper coefficients miss the deep failure. If c or d has a nonzero coefficient, the active satellite contribution is uniform. If only e is active among the deeper coefficients, the satellite residue has masses 7/15 and 8/15, both above 1/5.

Thus any n fixed queries, with arbitrary mixing of these moduli, distinguish on average at most 5n/6 positions against the actual row. Since all sampled alternatives fail, forcing distance D requires n≥ceil(6D/5). This weighted witness avoids needing those moduli to share a linear subspace.

## Exact fixed and adaptive costs

Modulo five, x=a+f and y=e suffice: x=0 forces a=f=0, and y=0 leaves e=0 or 5, not the e=6 required by the deep failure. Consequently the simultaneous clean zero report is safe for all nuisance choices. The six projective directions on (x,y) supply a bank of distance five, using positive weights on [16,98] by replacing zero residue weights by five. For D=5m+r take m full banks and, when r>0, r+1 distinct directions. This attains
```
g(D) = D+ceil(D/5).
```
Accordingly the exact fixed price is g(2E+S+1) with E wrong replies and S marked erasures.

The adaptive price is exactly **g(E+1)+E+S**. For the upper bound take the fixed distance-(E+1) bank, advance only on a reported zero, retry on erasures or nonzero reports, and reject on the (E+1)st nonzero report. An accepting failing input would have needed at least E+1 false zeros among the completed bank. The actual row reaches acceptance despite up to E nonzero replies and S erasures. For the lower bound first spend S erasures and follow the reference for g(E+1)−1 received replies. That prefix, considered as a fixed list, leaves a failing witness with at most E disagreements by the fixed lower bound. Give that witness's next E answers, keeping both reference and failing alternatives within their lie budget for the entire prefix. An algorithm stopping earlier cannot distinguish them either. The construction and lower bound allow repetitions.

**Scope of the alphabet.** This closes every D for mixed *prime* moduli up to five. It does not include modulus four; its even coefficients can keep all satellite replies odd. By the earlier one-query impossibility for any modulus at most five, D+1 is still a general mixed-alphabet lower bound. It matches the displayed fixed price through D=5, and yields the matching adaptive lower bound when E≤4. For larger D or E, allowing modulus four among the queries is a separate constraint and is not settled here.

This is an exact fixed-envelope certificate calculation. It neither supplies the height envelopes from actual primes nor proves the infinite wall.
