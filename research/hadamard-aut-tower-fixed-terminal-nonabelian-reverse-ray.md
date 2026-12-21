# A fixed finite terminal already has an entirely nonabelian reverse ray

The [finite-menu obstruction and abelian reverse-ray classification](https://github.com/eliottcassidy2000/math/blob/9562ae60429b384e206d4b52d76542e209c8d5a7/research/erdos-tower-halting-escape-normal-form-and-recaman-tournament-clock.md) suggest looking for a nonabelian reverse ray. That condition alone can be achieved by padding, even with the **natural** terminal fixed.

Let P be a nontrivial perfect complete group, for example the [Mathieu simple group M11](https://brauer.maths.qmul.ac.uk/Atlas/v3/spor/M11/) with trivial outer automorphism group. For every finite abelian A, the derived group and center of P×A are respectively P×1 and 1×A. Both are characteristic and generate their direct product; thus
Aut(P×A) ≅ P×Aut(A).

Put G_j=P×C_(2·3^j) for j≥0. By the units of a cyclic group and the Chinese remainder theorem, Aut(G_j)≅G_(j−1) for j≥1, while Aut(G_0)≅P. So P←G_0←G_1←⋯ is an explicit computable reverse ray with every group nonabelian, and with natural stabilization at exactly j+1 from G_j. It neither branches nor hides the height: the cyclic center records j. Thus existence of a nonabelian reverse ray, or even unbounded height over a fixed nonabelian natural terminal, is not the difficult test. A sharper *construction objective*, not a proved necessary property of all compilers, is to find a reverse ray with infinitely many directly indecomposable nonabelian rungs, or one in which the nonabelian part is not a fixed, removable complete perfect factor.
