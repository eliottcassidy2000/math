# A linear field-size bound for irreducible symmetric paths

The [Paley quotient path construction](hadamard_symmetric_cubic_contacts_and_path_realization_20261212.md) uses a trace form with nonzero leading Gram minors. Counting a singular trace form by its **kernel line**, rather than bounding the degree of its determinant, improves the sufficient field size from quadratic to linear: every degree-d irreducible over an even field of size Q>=d has a symmetric tridiagonal realization with all d-1 contacts nonzero. The proof also gives a quantitative count of all path realizations with a fixed ordered support.

This is a separate sufficient bound, not a proposed replacement for the all-degree binary theorem. Over F2 the [Cattell–Muzio synthesis](https://dspace.library.uvic.ca/bitstream/handle/1828/9439/Cattell_KevinMichael_PhD_1995.pdf#page=124) already realizes each irreducible by a rule-90/150 path; for d>=2 it gives the two reversed words. The argument below works for arbitrary field coefficients and weighted contacts.

## Count singular prefixes by incidence

Let alpha have degree d over F_Q, take E=F_Q(alpha), and for beta in E^* use b_beta(x,y)=Tr_(E/F_Q)(beta xy). Write W_i=span(1,alpha,...,alpha^(i-1)). The restricted form on W_i is singular exactly when some line [f] in W_i satisfies Tr(beta f g)=0 for every g in W_i. For each fixed nonzero f, multiplication by f is invertible in E, so the i conditions have rank exactly i by nondegeneracy of the trace pairing. There are Q^(d-i)-1 nonzero beta satisfying them. There are (Q^i-1)/(Q-1) possible kernel lines. Thus the fraction of bad beta for any one prefix is at most
    [(Q^i-1)(Q^(d-i)-1)]/[(Q-1)(Q^d-1)] < 1/(Q-1),
strictly, independently of i.

The full trace form is always nonsingular. Union over i=1,...,d-1. Even when Q=d the sum of the strict bounds is less than one. This proves that a good beta exists and that random beta succeeds with probability strictly greater than 1-(d-1)/(Q-1) for d>=2. If desired the displayed finite incidence bound gives a positive quantitative margin already at Q=d.

For a good beta use ordinary Gram–Schmidt on 1,alpha,...,alpha^(d-1); every pivot is a unit. Normalize using the unique square roots in the even field. Multiplication by alpha is symmetric and maps W_i into W_(i+1), so its matrix is tridiagonal; the leading power at each next step forces each off-diagonal contact to be nonzero. Its characteristic polynomial is the requested irreducible. A matrix with a disconnected contact graph has reducible characteristic polynomial, so d-1 contacts is the minimum.

## The parameter count is exact

Fix the coordinate path 1-2-...-d. A matrix with these nonzero contacts makes e_1 cyclic, and f(alpha)->f(J)e_1 identifies E with the labeled coordinate space. Pulling back the dot product gives a unique b_beta with Tr(beta)=1. Its leading Krylov spaces are exactly the first i coordinate axes, so every prefix restriction is nonsingular. Conversely the normalized Gram–Schmidt construction for such beta recovers exactly the original coordinate path: the i-th residual is a nonzero multiple of e_i and normalization chooses e_i (the square root is unique).

A good beta has Tr(beta)!=0, and multiplying beta by a scalar in F_Q^* does not change the normalized matrix. Each scalar orbit has exactly one trace-one member. Consequently the exact number of such weighted paths is #good beta/(Q-1), and in particular it is at least
    [Q^d-1 - sum_(i=1..d-1) (Q^i-1)(Q^(d-i)-1)/(Q-1)]/(Q-1).
Allowing all labeled path supports multiplies the ordered-support count by d!/2 for d>=2. This counts symmetric coordinate paths, not roots with additional Paley packet or prescribed-contact restrictions.
