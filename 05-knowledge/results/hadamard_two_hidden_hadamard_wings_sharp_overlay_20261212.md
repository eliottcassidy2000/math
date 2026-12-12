# Gluing two wings that each have one hidden Hadamard column

Extend [the unchanged 56/36 coupling](hadamard_exact_gluing_cost_fixed_56_36_apex_banks_20261212.md). Take a balanced sign bank of a rows with a−2 visible mutually orthogonal columns, and a second balanced bank of b rows with b−2 such columns. Keep both original uniform distributions and require all cross-products zero. The minimum joint uniform bank has **ab/2 rows**. For two 34-contact wings (36 rows apiece) that is 648, with all minimum labeled overlays classified below.

Each wing's only missing centered direction is a balanced sign vector z or w; the normalized projection argument from the previous note supplies it. Let J be the nonnegative integral multiplicity table of an overlay of total N. Uniform marginals and cross-orthogonality give

    J = N/(ab) J_all+z u^T+v w^T,

for suitable vectors u,v. Indeed, in the centered row and column spaces project to the visible contact spans; the visible-to-visible block vanishes. The remaining centered pieces factor through either of the missing lines.

If two rows have the same z sign, their difference is an integer multiple of w. If different, one row must then contain at least one in each of the b/2 columns of a half. This contradicts row sum N/a<b/2. Symmetrically, if N<ab/2 every pair of columns of the same w sign is identical. Then J is constant on four equal blocks, and a positive row must use at least one full half, again impossible. This proves the lower bound. At equality either align or anti-align both halves to attain it.

**All equality cases:** if two rows within a z half differ, equality of row sum with b/2 forces them to be the two pure w-half indicators. In that z half every row is one of those two indicators. Consequently columns with the same w sign agree on this half; their difference on every row is proportional to z, so they agree globally. Therefore every row chooses one w half, and precisely a/2 rows choose each. In the other case there are no differences within z halves, so every column chooses one z half and precisely b/2 columns choose each. The two descriptions overlap only in the aligned and anti-aligned half couplings. Hence the exact number of minimum labeled multiplicity tables is

    binom(a,a/2)+binom(b,b/2)−2.

These claims preserve prescribed uniform marginals and cross-wing apex means, not arbitrary named local attachment distributions.
