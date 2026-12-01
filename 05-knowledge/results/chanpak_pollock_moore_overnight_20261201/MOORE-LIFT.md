# Moore 50 words: only affine constraints remain after mod 18

This extends the [joint mod-6 certificate](MOORE-WORDS.md) for the ten-fibre order-54 shell. Keep the fivefold development, so ten normalized seeds generate all fifty words and the 45 column pairs reduce to nine orbits.

## Why the first-moment rank is exactly 46

For each column-pair orbit sum the six coefficient rows of the mod-6 buckets in the linear filter. The result, on each seed, is the linear form \(\sum_{\rho}(x_{\rho j}-x_{\rho i})\), where \(\rho\) runs over the five rotations. There are four within-pentagon pair orbits, for which it vanishes. The five between-pentagon pair orbits give the same linear form after choosing their directions consistently, so four additional independent linear combinations vanish. This gives rank at most \(54-8=46\). The previous exact eliminations give rank 46, so the deficit is precisely accounted for by the geometry.

A bounded heuristic mod-18 attempt on this one mod-6 certificate (36 starts, 240,000 local updates per start) did not solve the histograms. Its best candidate matched 34 of the 54 representative histograms, with each of the other 20 requiring one entry to change high residue. This is not an impossibility certificate.

## Mod 18 to mod 54 is an affine hyperplane avoidance problem

Suppose that an exact mod-18 list is found for the same shell. Lift each seed coordinate by \(18x\) with \(x\in\mathbb F_3\), keeping the normalization. In a fixed representative orbit and bucket \(d\bmod18\), the high digits \(z_i\) of the pair differences are affine functions: difference of the new seed digits plus the carry from the two low residues. The four old forbidden shifts are distinct modulo 18 in every column pair (checked in the replay). Thus there are only two cases in a bucket.

* Size 3, no forbidden shift: require \(z_1+z_2+z_3=0\) and \(z_1\ne z_2\). Over \(\mathbb F_3\) a zero-sum triple is either all equal or all distinct, so this is equivalent to having all three high residues.
* Size 2, one forbidden shift with high digit \(t\): require \(z_1+z_2=-t\) and \(z_1\ne z_2\). The two unequal values must be exactly the allowed ones.

This gives **162 affine equations and 162 affine nonvanishing conditions** over \(\mathbb F_3\), independently of which mod-18 witness is used. No count inequalities are needed at the final stage: solve the affine equations first, then avoid the indicated hyperplanes in their solution space. This is an exact reformulation of the mod-54 difference histogram requirement, not a mod-54 witness, and says nothing yet about remote wiring.

Run **node moore-final-stage-replay.js** to check the shell's 18-distinctness, the nine pair orbits, and both finite field tests.
