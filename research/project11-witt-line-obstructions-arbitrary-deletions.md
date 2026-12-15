# Exact Witt line-obstruction cost after arbitrary whole-puncture deletions

[Cauchy's binary twofold result](https://github.com/eliottcassidy2000/math/blob/75211004e73ee342474059f15e2e276fa17afb4b/research/project11-witt-binary-twofold-optimal-line-obstructions.md) treats one deletion, with distinct lines. The arithmetic obstruction behind the extra line gives a sharp multiset cost for every field and deletion budget, and several sharp distinct-label regimes.

Fix a full effective residue mark space of dimension n≥3 over F_q. With n−1 common marks, codimension cap two, and up to λ−1 deletions of whole labeled punctures, put M=[n]_q, R=[n−1]_q, and r=λ mod (q+1) in {0,…,q}. The **least size allowing repeated punctures** is

    n even:  λ M/(q+1);
    n odd:  (λ M + rq)/(q+1).

For arbitrary products, robust failure requires the dual point sets to cover each point at least λ times; otherwise delete its incident punctures and the surviving span repairs all. In a single rank-one tight trace chart λ-fold coverage is also sufficient and every dual line is a genuine puncture. Repeated lines in the construction mean repeated labeled copies, not distinct annihilators. Lower bounds below allow subspaces of dimension at most two, since enlarging any smaller block to a line preserves coverage and count.

## Forced arithmetic slack

Let E be the nonnegative multiset of excess incidences over λ per point. Its mass is N(q+1)−λ M. The off-hyperplane contribution of a projective line is 0 or q; the off-hyperplane contribution of the full space, counted λ-fold, is λq^(n−1). Thus E has off-hyperplane masses divisible by q.

For completeness the length of a q-divisible multiset is a nonnegative combination of q and q+1 (the first case of [Kiermaier–Kurz](https://arxiv.org/abs/1707.00650)). Write its mass E₀=aq+b with 0≤b<q. Every hyperplane has mass at least b, since its mass is b modulo q. The average is E₀[n−1]_q/[n]_q < E₀/q when E₀>0. If a<b then E₀/q<b, contradiction. Hence E₀=(a−b)q+b(q+1). Conversely take those numbers of points with multiplicity q and projective lines. When n is odd, M≡1 modulo q+1, so E₀≡−r. In any nonnegative combination of q and q+1, the coefficient of q must then be r modulo q+1, and E₀≥rq. This proves the lower bound. In even dimension the plain incidence lower bound suffices.

## Attainment

In even dimension use a line spread (the F_(q²)-lines) repeated λ times. In odd dimension each Singer orbit on projective lines is a (q+1)-fold cover: the Singer group is regular on projective points and its line stabilizer is trivial. Indeed a non-base-field scalar stabilizing a two-dimensional F_q space would make it a module over a degree-two subfield, impossible in odd degree. Take (λ−r)/(q+1) such orbit copies and r copies of an optimum one-cover with size (M+q)/(q+1). This attains the exact cost and is realized at all truncations in one rank-one comparison as before.

## Distinct labels: exact at every multiple and at two top-edge loads

In odd dimension the Singer orbits partition all lines, so one can use distinct lines at every multiple of q+1 up through R. In even dimension there is one exceptional orbit, the spread of all F_(q²)-lines, and all other orbits have multiplicity q+1. This gives distinct attainments for λ≡0 or 1 modulo q+1 up through R. The following two odd-dimensional edge cases also attain the same bound with distinct lines:

- **λ=R−1:** omit a partial spread leaving exactly q² points uncovered. Write the vector space X⊕Y with dim X=2 and dim Y=n−2; a graph family x↦ax with X embedded in F_(q^(n−2)) covers every point outside Y once. Recurse on Y to dimension three; there take one line, leaving q² points. Complement inside the set of all lines. The covering excess is q² as predicted (here r=q).
- **λ=R−q:** omit a q-fold packing that covers every point except one exactly q times. In the same decomposition take q different cosets of the multiplication graph family inside Hom_Fq(X,Y). These are disjoint families of actual lines, each covering once outside Y, and all graph lines disjoint from the lines lying in Y. Recurse to a projective plane, where all lines avoiding a fixed point cover the other points exactly q times. The complement gives excess q at the single marked point, as predicted (r=1).

The replay checks the binary complementary constructions in dimensions 3,5,7 and the exact threefold Singer loads. No general equivalence between distinct-label and multiset prices is claimed for the intervening loads. Also no assertion for fewer than n−1 shared marks, where many-block survival in each dual subspace is not pointwise coverage.

## Archive connections

- [Two-branch hidden length and partial spreads](https://github.com/eliottcassidy2000/math/blob/f83eaf137cd4c4ddcefec54772469dd9850d662d/05-knowledge/results/absolute_two_branch_hidden_length_partial_spread_cliff_20261211.md): private branch-length loss is controlled by a packing, here the complement of a robust cover.
- [Shared square-sum intervals for subdivided stars](https://github.com/eliottcassidy2000/math/blob/4d70cbba93b902b6b839102adc74f2e026b38ec8/research/square_sum_shared_interval_many_subdivided_stars_20261214.md): sharing a bank and repeating an actual label are different operations. The coset construction enforces genuine distinctness on one carrier.
- [AM-fair Collatz pairing ladder](https://github.com/eliottcassidy2000/math/blob/a754aac33ebcc827b6dc3907491aec5800a210fd/01-canon/theorems/THM-4470-collatz-pairing-ladder-am-fair-and-defect-blind.md): exact cancellation tests detect or miss a defect depending on the pairing. Here all hyperplanes together impose the q-divisible length obstruction, replacing XOR with a field-wide census.

Fixed local comparison only; whole-puncture deletion is not a wrong read or a prime-change lift.
