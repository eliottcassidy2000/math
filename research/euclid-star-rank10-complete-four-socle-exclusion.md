# Complete fourth-socle rank-ten exclusion of new maximal spaces

All admissible rank-ten spaces with four-dimensional socle intersection lie in the known Klein carrier P. Their count is exactly **338,272** by the previously verified [rank-ten downset census](https://github.com/eliottcassidy2000/math/blob/988cd77ccfd1917f042898149c13bbd8b5dcaa34/research/hadamard-star-rank10-exact-rank11-downset-incidence-fiber-census.md). Together with [the five-and-above closure](https://github.com/eliottcassidy2000/math/blob/85bbff5d84bd16b7a79f01ac7ee12391960083f6/research/euclid-star-rank10-complete-five-socle-exclusion.md), the count with socle intersection ≥4 is 3,141,107. The only potentially new maximal rank-ten spaces now have socle dimension 2 or3.

## Actual two-sided cuts

For each of the 3,309,747 rank-four cuts of S, retain its two-sided joint annihilator if dimension≥10. There are distinct carriers by dimension: 10:191; 11:1526; 12:173; 13:261; 14:15; 15:35; 16:4; 17:15. Applying rank≤2(dim A−10) to all 2047 linear combinations leaves 72: three dim13, fifteen dim14, 35 dim15, four dim16 and 15 dim17.

The three dim13, 35 dim15, and the old one dim14 are literally the same actual carriers as the b≥5 proof (basis equality checked). Their common joint radicals are respectively dimensions5,5,7, all in S. A rank-ten U outside P has no extension at rank11 since the entire rank-eleven census lies in P. Hence U must contain the entire common radical of any carrier containing it. These 39 cannot supply a new rank-ten space with b=4.

The fourteen new dim14 carriers each have one originating four-cut T. On A/T, dimension10, the rank-eight alternating combination has radical2. A joint-null six-space in this quotient is maximally isotropic and contains that radical. Its full joint annihilator has dimension4 in twelve cases, and 6 in the other two. The latter two entire annihilators both fail joint nullity, excluding this category.

## Escaping vector search in the four dimension16 and fifteen dimension17 carriers

Each has one originating four-cut T, the actual common radical and contained in P. Work on A/T, dimension12–13. A putative rank10 U not in P gives a six-space containing an escaping x. Test the self-pairing of x, then its both-sided common annihilator C. Necessary conditions are dim C≥6 and rank(B|C)≤2(dim C−6) for every linear combination of named forms.

Exact census: 106,752 representatives outside P; 102,144 self-null; 31,920 pass the dimension threshold. Deduplication within each carrier gives 14,214 dimension6, 3,936 dimension7, 570 dimension8 and 12 dimension9 annihilators. A single named form rejects 17,982; a combination rejects 696 more. Only 54 survive: 42 dimension8 with max alternating rank4 and 12 dimension9 with max alternating rank6. Each six-space is maximally isotropic for that alternating form. It must contain its radical, so only 42·15+12·135=2,250 Lagrangian quotient lifts need be tested. None passes ALL the original pairings.

Thus every candidate outside P is excluded. This is not merely a bound on outside dimension or on the count of extendible objects. It closes the entire b=4 stratum using the prior global rank11 classification, irrespective of maximality elsewhere.

[Exact replay](https://github.com/eliottcassidy2000/math/blob/5c806a88d437f71b8305e0f7e918a087ea6866cb/research/code/euclid-star-rank10-four-socle-escape-rank.js).

## Three older mechanisms

- [Quadratic four-omission failure tables](https://github.com/eliottcassidy2000/math/commit/33a83cacb199340c579555c9af634cbaed6dcb35) keep exact coefficients instead of the Boolean overflow indicator; similarly we test the actual simultaneous pairings, not the alternating rank alone.
- [Fermat carry parity separation and two-coordinate rank spectrum](https://github.com/eliottcassidy2000/math/commit/51b195a6daf25906d74fcef79e70151fd8096228) distinguishes transport gates by exact named rank profiles; the residual 54 carriers likewise retain literal forms rather than the coarse rank threshold.
- [Globally minimal four-equation crown certificate](https://github.com/eliottcassidy2000/math/commit/1c44a70b8013053bd7e46f4f519accb0665beff8) insists on all actual witnesses when an aggregate shortcut is insufficient. Here all 2,250 residue quotient lifts are explicitly checked.

No global conjecture claim.
