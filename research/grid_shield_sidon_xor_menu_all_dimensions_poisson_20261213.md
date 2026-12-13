# A Sidon XOR menu removes the lattice restriction from the coverage window

[Euler's subspace-menu theorem](https://github.com/eliottcassidy2000/abstract-structures/commit/ae0ecb96e66a8d034f802d5b9ee9942c9a3ffd76)
gives a Poisson window, conditioned on both middle weight and
syndrome, along admissible powers-of-two subspace sizes. A
different menu gives the same sharp window at **every address
dimension**, with arbitrary integer degree, and also handles
a prescribed fixed number of partners at each address.

Let N=2^R with addresses F₂^R. Fix a positive integer q.
Use a menu D of d nonzero differences, and let a bad address
have fewer than q same-color neighbors among x+D. Color the
addresses by membership in a uniformly chosen odd-size w
middle-layer set with |w−N/2|≤1, conditioning on any prescribed
XOR syndrome. One can choose D at every sufficiently large R
so that, whenever

    λ_N = N·2^(−d) Σ_(j=0)^(q−1) binom(d,j)

stays bounded, with d=R+O(log R), the number of bad addresses
has the Poisson law with parameter λ_N up to o(1) in the
usual sequential sense (if λ_N→λ, convergence to Poisson(λ)).
In particular the fraction with simultaneous q-partner coverage
on the word and its complement is e^(−λ_N)+o(1), uniformly in
the syndrome. At q=1, d=R+c gives e^(−2^(−c))+o(1) for every
integer R, not just where a subspace cardinality fits.

## Use bounded overlaps rather than clone the entire coset

Choose C={0}∪D with all XORs of distinct unordered pairs
distinct. Starting from zero, a new element must avoid at most
O(|C|³) old triple sums and old elements. As d=O(R), a greedy
construction exists. A translate x+C intersects a different
translate y+C in at most two positions: a common point forces
a pair of elements of C whose XOR is x+y, and this pair is
unique. If connectivity is useful and d≥R, one can start with
zero and the standard basis, whose pair XORs are already distinct.

In the independent fair-bit model, a bad event has probability
p_d=2^(−d) Σ_(j<q) binom(d,j), since conditional on the
central color each neighbor independently matches it with
probability 1/2. For k fixed the number of ordered k-tuples
of distinct centers with any intersecting closed neighborhoods
is O_k(N^(k−1)d²): all intersecting shifts belong to C+C.
Their joint probability is at most O_k(p_d^k). Indeed union
size is at least k(d+1)−2 binom(k,2), and the possible
consistent local patterns are no more than the product of
the k bad-pattern counts. For the other tuples independence
gives p_d^k exactly.

Now fix the total weight and XOR syndrome. On the exposed union
of ≤k(d+1) sites the probability of any local pattern has
relative error 1+o(1) from fair bits, uniformly in the pattern
and the syndrome. For weight alone this is the falling-factorial
sampling estimate 1+O_k(d²/N). For the syndrome, the remaining
pool has M=N−O_k(d) sites and remaining weight M/2+O_k(d).
Each nontrivial character originally has balanced signs, so its
remaining sign counts differ by O_k(d). Its fixed-weight
character average is a coefficient of (1+z)^A(1−z)^B divided
by the middle binomial, hence at most
2^(−M/2+O_k(d+log N)) in magnitude (factor (1−z²)^min(A,B)).
Fourier inversion gives syndrome probabilities
(1+o(1))/N after any exposed pattern. Before exposing sites
the syndrome is exactly uniform by translation and odd w.
This proves the uniform relative pattern estimate.

The k-th factorial moment is consequently
(λ_N)^k+o(1), since overlapping tuples have total contribution
O_k(d²/N) when λ_N is bounded. Taking subsequences proves the
stated Poisson and zero-event laws. In particular for fixed
q the arbitrary-size critical menu is around
R+(q−1)log₂ R differences, with the constant offset retained
through the exact λ_N (ordinary integer rounding can change it).

This only prices menu coverage. It does not assert that the
actual witness helpers achieve optimum cost for this menu,
or force these addresses in an Erdős #600 extremizer.
