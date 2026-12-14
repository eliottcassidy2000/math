# Choosing collision centers without Dickson

The [one-steering-prime spectrum](https://github.com/eliottcassidy2000/math/commit/fecec082a7be757a95866f969cf862caaf68fdc2) used Dickson first to make both ports prime, then to realize prescribed full row counts at prime inputs. The first use is unnecessary if a residual port is allowed to be composite. In fact we can force each companion residual to be composite, with a private factor of any prescribed positive valuation. The count calculation already works at composite residuals: bounded rational congruences of unit residues lift to equalities by taking the modulus larger than the finite list of cleared numerators.

## Unconditional center lemma

Fix the finite list of proposed counts and choose the dyadic valuations (v_i) furnished by the spectrum theorem. Select successively a prime (d_i) with (r_i=2d_i+1), imposing the original residues (d_i=2^{v_i+1}-1) modulo (2^{v_i+2}), (d_i=2) modulo 9, and (d_i=1) at each prime 5 through the frozen cutoff. Also:

1. For each prime (b) dividing any previous (d_jr_j), avoid (d_i=0,1,-1/2) mod (b). The old ports have no frozen prime factors, so (bge5); avoiding these at most three classes is possible. This keeps the new d and r coprime to the old ports, and keeps the old port factors out of the new (d_i-1).
2. For each remaining prime (bge5) dividing an old (d_j-1), choose (d_i) nonzero and not (-1/2) mod (b). If b is frozen, the frozen residue 1 already does this. For b=2,3 the frozen residues already make (r_i) a unit. Thus new companion factors cannot enter any old (d_j-1).
3. Optionally take a fresh prime (b_i) larger than all old ports and freeze (2d_i+1) at any desired exact positive (b_i)-valuation; the required residue for (d_i) is a unit. Then choose d_i larger than both that power and every old port.

These are all compatible unit residues. Dirichlet supplies arbitrarily large prime d_i. The only crossings at which a port prime divides another row numerator on the simultaneous minus phase are the intended (d_i|r_i-1): the (r_i-1=2d_i) crossings follow from pairwise coprimality, and the (d_i-1) crossings from steps 1–2 and size. Taking a center larger than all the size guards for its divisor boxes is part of the same Dirichlet choice.

Now run exactly the second CRT from the spectrum theorem, imposing (P=-1) at every whole residual (r_i) as well as d_i. All cofactors are units at prime divisors of composite ports by the center lemma. Therefore a single application of Dickson, to the input and the normalized cofactors, gives the same full joint count spectrum with explicitly composite companion ports. Even without Dickson the CRT supplies infinitely many prime inputs by Dirichlet satisfying all named and exact prime-power valuation constraints; only the required primality of the normalized cofactors is not supplied by that unconditional argument.

This distinguishes selecting a collision graph (elementary local constraints) from selecting full multiplicities (primality of specified quotients). It also avoids conflating fixed-small-port exceptions with the arbitrary-size exact spectrum.
