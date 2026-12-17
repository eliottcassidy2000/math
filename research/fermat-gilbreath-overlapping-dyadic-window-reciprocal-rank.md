# The overlapping Gilbreath window rank is controlled by the next dyadic cutoff

Continue [Littlewood's disjoint near-dyadic window law](https://github.com/eliottcassidy2000/math/commit/2a8cbcbfca6c5625f98f87b341e01b833e176ca6). Let P be a power of two, 0≤h<P, D=P+h, and 1≤w≤D. Fix the two width-w input windows starting at 0 and D; study the conditional rank of the width-w output of (1+shift)^D at 0. All ranks are over F₂. Put s=P−h and g=D−w. The exact conditional rank is

    min(w,2h)    if w≤s;
    min(g,s)     if w≥s.

The two formulas agree at w=s. The first is the disjoint-strip result in the cited proof. The second allows the two contributing strips to overlap, and includes w=D (no unknown bits).

After subtracting the two fixed windows, the only unknown input is a polynomial V(z) supported on the gap, translated to degrees 0,…,g−1. By reciprocal symmetry of the binomial polynomial, the output is the coefficients at indices g,…,g+w−1 of V(z)(1+z)^D. Those indices are <2P. The key identity is

    (1+z)^D = (1+z^(2P))/(1+z)^s.

Thus the unknown output is a tail of V/(1+z)^s. Long division contributes a polynomial supported below g, so only the remainder modulo (1+z)^s matters. Any s consecutive coefficients of the tail detect that remainder exactly: a zero block there propagates forward by the constant coefficient 1 in the recurrence. Then the rational series would be a polynomial, so the proper remainder must vanish. This applies whenever w≥s, and the remainder map from polynomials of degree <g has rank min(g,s). All remaining unseen changes are precisely the multiples of (1+z)^s in the gap. This is a reciprocal Paschal recurrence rather than two independent noisy ends.

Example P=1024,h=1023: on each 2047-term support every Pascal coefficient is one. Every admissible width from 1 through 2046 leaves exactly one possible unknown bit in the output, the entire gap parity. For fair input the exact joint rank is 2w plus the displayed conditional rank, hence the probability of simultaneous zero words is 2 to the negative of that rank. Independent binary elimination through P=64 matches the overlapping formula. The actual-prime parity tape need not follow fair bits, and this does not bound the integer Gilbreath wall.

Related checks: [Pascal dyadic suffix recursion](https://github.com/eliottcassidy2000/math/commit/6bf79d0506e8a8086d15c32da1e54e06acf29e72) also divides by a binomial operator but optimizes Hamming weight; [sparse induced Dirichlet boards](https://github.com/eliottcassidy2000/abstract-structures/commit/1eead8847e5fa35e61e186a430fa25ef6710d2a8) recover marked values without implying positivity; [Latin-sheet prime-power ranks](https://github.com/eliottcassidy2000/math/commit/4edb80768067233e5506e9a0c51bfe11097da14e) show when field recovery cannot replace integral depth. These are different predicates on different carriers.
