# Duplicate free-start wheel repairs of palindromes: two different exponential clocks

This extends the [mod-three shear census and prime-3 anchor](https://github.com/eliottcassidy2000/math/commit/2f90e7a476757fc2c9fa1c8f82006d4791faf91d) and the [fixed-shear sign-pair count at general primes](https://github.com/eliottcassidy2000/abstract-structures/commit/6dcca08e71434cd4275e75e8a00c17d50ac95943). It is an exact asymptotic for uniform **residue patterns** over a fixed prime field, not a frequency law for prime gaps.

Fix an odd prime p≥5 and set k=(p−1)/2, t=mp. A palindrome has width 2t or 2t−1 and t independent half-gap residues. Let N_1 count the patterns with at least one admissible common shear mod p, and N_2 those with at least two distinct admissible shears. Define
     
    B=(p−3)^4 (p−4)^(p−4),
    A=(p−2)(p−3)^2 (p−4)^(p−3),
    D=binom(p,2) k(k−1),
    Z=(p−1)(p−2)^(p−1).

Then the exact first two asymptotic scales are
     
    even width: N_1 = p k (p−2)^t − D B^m + O_p(A^m),
                N_2 = D B^m + O_p(A^m);

    odd width:  N_1 = p (p−1)^t − binom(p,2) Z^m + O_p((p−2)^t),
                N_2 = binom(p,2) Z^m + O_p((p−2)^t).

Here A<B<(p−2)^p and (p−2)^p<Z<(p−1)^p. In either parity, conditioned on having a repair, the repair is unique except on an exponentially small fraction of the residue patterns. At even width the leading repeated repairs omit **different nonzero sign pairs**, not the same pair; at odd width the leading events both omit the center residue. For p=5 the competing per-period bases are 243,16,12 at even width and 1024,324,243 at odd width.

## Center, shear, and labeled omission

Subtract the centered offset (average of the first and last offsets, well defined mod p), then keep the t coordinates on the right. Reflection supplies their negatives on the left. If width is even there is also the middle zero. These t coordinates are free: differences recover the right half-gaps and, at odd width, the innermost right coordinate is half the central gap. A shear c changes the t coordinates z_j to z_j+c h_j, where h_j=j at even width and h_j=j−1/2 at odd width, j=1,...,t. Each h mod p occurs m times. Since absolute translation of the entire offset set does not change coverage, a shear works iff it omits an orbit under negation. At even width the only possible omitted orbits are nonzero pairs {a,−a}; at odd width {0} is allowed as well.

Keep an event label (c,P) for a shear and one particular missing orbit. For any prescribed finite list E of labels, the intersection size is exactly
     
    product over h in F_p of (p − |union_{(c,P) in E}(P−ch)|)^m.

This product also gives exact finite intersection counts at arbitrary t when each column is used with its actual multiplicity. Forgetting the label before counting would confuse a single repair that misses two orbits with two different shears.

## Even width

A singleton event has (p−2)^t patterns. At the same c two different labels have (p−4)^t patterns. At different c, consider the overlaps of the two forbidden sign pairs in each h-column. If the pairs agree, the two forbidden pairs coincide once, intersect in one element twice, and are otherwise disjoint. This gives A^m. If the pairs differ, the four pairwise differences are distinct, so their overlap has one point in exactly four columns and is empty otherwise. This gives B^m. The ratio A/B=(p−2)(p−4)/(p−3)^2 is strictly less than one.

Any third distinct event imposed on a B-type pair decreases its per-period product to at most B·(p−4)/(p−3)<A. Indeed pick one forbidden line of that event that is not one of the original four forbidden lines. Its p points, one per column, cannot all lie on the original four lines: it meets each at most once. At a new forbidden point there were at most p−3 allowed residues before imposing it. This is where the line geometry reappears after the [affine blocking argument](https://github.com/eliottcassidy2000/math/commit/378683c264fdedf80f9e12728329064b0ebc8ff7), but the extremal blocking theorem alone does not count overlaps. The other pair and higher intersections are already O_p(A^m). Bonferroni through pairs now gives N_1, since there are D distinct B-type pairs. To count N_2, take the union of cross-shear pair events: B-type pairs again dominate, and any overlap of distinct pairs requires at least three distinct labels, already bounded. This proves both expansions.

## Odd width

At a named shear, omitting the center is a larger event of size (p−1)^t. All nonzero-pair omission events together contribute at most O_p((p−2)^t), to N_1 or N_2. For different shears the two forbidden zeros coincide exactly at h=0 and are distinct in every other column, giving Z^m. Any three distinct shears give at most [(p−1)(p−3)^(p−1)]^m, which is O_p((p−2)^t). Bonferroni for the union of single center omissions and then for pairs yields the two formulas. The omitted center residue here moves with the shear in the original uncentered offsets; it does not keep a named starting prime or a normalized fold entrance.

The [July connected-count archive](https://github.com/eliottcassidy2000/math/blob/b41a1fce4a08bfeb6e3393f5f150d6a3b9436dfe/01-canon/theorems/THM-684-t3-connected-cascade.md) supplies the methodological warning: without separating intersection layers, the raw third statistic can mostly measure lower-order contacts. Here the affine product identifies the leading second layer exactly; no claim about the prime-3 apex follows.

Replay checks 44,900 raw palindromes against the centered rule, 3,234 exact pair products, and 11,348 triple bounds. For p=5,t=5 the exact count histograms for 0,...,5 repairs are even (1160,1585,320,40,20,0) and odd (120,445,1280,920,340,20).
