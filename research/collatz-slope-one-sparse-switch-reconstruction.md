# A small switch count makes the ordered moment receipt invertible

In the [ordered growing-wheel bank](https://github.com/eliottcassidy2000/math/blob/a896e00ec4e3ebce4686b8012f2f8ef88f393929/research/collatz-slope-one-wheel-lifts-to-ordered-moments.md), the first d binomial moments together with the count do not recover an arbitrary binary word. But if there are at most d switches (or at most d nonswitches), they recover the exact order, not just a summary.

Let the count be m≤d, and let the distinct trailing indices of switches be t_i. The moments Σ binom(t_i,j) for j≤m determine power sums p_j=Σ t_i^j by the triangular change of basis (diagonal j!). Newton's identities determine all m elementary symmetric functions from p_1,…,p_m over the rationals. The monic polynomial with these coefficients has the t_i as its roots, so factoring it over the integers or testing every index locates all switches. For a sparse complement, subtract the observed moments from the known moments of all H indices and run the same decoder.

If the count bound d is fixed and the packet parameters are chosen so each moment fits below Q, this costs O_d(log H) bits as in the general lift. Arithmetic here is performed on the uniquely lifted integer moments, not by assuming j! is a unit modulo a composite Q. A Prouhet collision for unrestricted strings does not contradict sparse decoding: it cannot have at most d marked positions on either side when the matching count and first d moments are supplied.

An immediate consequence at d=2: the count and centroid alone leave an ambiguity such as {0,3} versus {1,2}; the second binomial moment separates it. This is an exact readout for the named finite family, not a statement about descent.
