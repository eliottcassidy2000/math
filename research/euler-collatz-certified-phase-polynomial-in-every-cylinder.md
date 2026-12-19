# Both certified Collatz phases grow polynomially in every dyadic cylinder

This strengthens the [two-anchor density argument](hadamard-collatz-reversible-quotient-certified-phase-density.md). Write T for the shortcut map, c(y) for the certified phase (time to 1 modulo 2), and χ(y)=0,1 according as a 3-adic unit is 1,2 mod 3. For each fixed dyadic cylinder and either phase, there are at least C X^α certified seeds up to X for all sufficiently large X, where α≈0.3020122756 is the positive solution of

    (16/3)^(-α)+(64/3)^(-α)=1.

All constants may depend on the cylinder. No assumption on the other seeds is needed.

**Weighted odd-predecessor tree.** Start at y=5. For each odd unit y, there are three exponents a in 1,…,6 for which 2^a y≡1 mod 3, and among them exactly two give odd units y'=(2^a y−1)/3. In fact 2 generates the units modulo 9; for the three legal exponents y' runs through all three residues mod 3. Sort the two surviving exponents. The smaller is ≤4 and the larger ≤6, so the two child heights are bounded by (16/3)y and (64/3)y. The accelerated odd map sends each child to its parent, and the edge uses a shortcut steps. All nodes are distinct: distinct parents cannot share a child, and a repeated node across depths would force the root 5 onto a cycle (its odd successor is 1). Thus this is an actual infinite tree in the certified basin, not merely a language of potential branches.

Assign edge weights 16/3 and 64/3 in sorted order, and let W(v) be their product from 5. At the stopping antichain of first W(v)≥R, every W is between R and (64/3)R. Conservation of the weights W^(-α) gives sum 1 on this finite antichain, hence at least R^α distinct leaves with y≤5(64/3)R.

**Select the phase without thinning the count.** Append one more odd inverse step to each leaf. The two permitted exponents have the same parity χ(y); hence c(y')=c(y)+χ(y). The children have opposite χ(y'), so one can select either twisted phase c(y')+χ(y') at an additional height factor at most 64/3. All selected odd anchors are distinct since the forward odd map recovers the leaf.

Now fix the k-bit cylinder r mod 2^k and write T^k(r+2^kt)=b+3^s t. If s>0, b is a unit modulo 3. Multiply each selected odd anchor q by 2^e to land in b mod 3^s. The exponent lies in a fixed-length interval depending only on the cylinder: pick the least e in its residue class mod 2·3^(s−1) past a fixed threshold ensuring q2^e≥b. Its parity is χ(b)−χ(q), so the phase of the resulting seed is k+c(q)+χ(q)+χ(b) modulo 2. Both phases follow by choosing the twisted phase. Distinct odd anchors give distinct outputs by taking odd parts, hence distinct seeds. If s=0, simply select the needed parity of e for each anchor and use a bounded exponent with no congruence. In either case the seed height is at most a fixed constant times R.

This converts the two dense phases into matching polynomial lower bounds. It still does not bound the complement or identify Collatz with an automorphism-tower problem.
