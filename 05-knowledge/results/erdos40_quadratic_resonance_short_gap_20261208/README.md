# Erdős #40: local quadratic resonances and short-gap coloring

This follows the [gauge reduction](https://github.com/eliottcassidy2000/math/commit/7ba8ece3eff8907c48e205b9099213dabab931b4) and [reflected-arm ledger](https://github.com/eliottcassidy2000/math/commit/3b5b4b76388f287e7ed5f26cf3e4719e4948f143). The unrestricted [problem](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/40.lean) is not settled. We find a new local obstruction to regular square-root density and a separate condition on the collision structure of any counterexample to strong Erdős–Turán.

## 1. A local interval of indices suffices

Fix delta>0 and a rational number beta. Let a_1<a_2<... be positive integers. On an index interval [X,(1+delta)X], suppose

    |a_j - (lambda (j² + beta j) + gamma)| <= E,

where lambda>0 and gamma are arbitrary, and may change with the interval. Then some integer is represented as a_j+a_k with j<=k from this very interval at least

    exp((2 log 2 - o(1)) log X / log log X) / (floor(4E)+1)

times. The o(1) depends on the fixed delta and beta, not on lambda, gamma, E, or the sequence. In particular, a bounded-cap sequence cannot have such windows at arbitrarily large X with E <= exp((2 log 2 - epsilon) log X / log log X) for any fixed epsilon>0. An error growing as any fixed power of log X is therefore too small. A global quadratic model is not required.

### Proof: concentrate the norm, angular sector, and residue together

Choose integers m>0 and b with 2b/m=beta. Completing the square makes the sum of two model values an affine function of (mj+b)^2+(mk+b)^2. We will build many pairs with this same norm, both coordinates congruent to b mod m, and both corresponding indices in the prescribed interval.

Take the first k rational primes p=1 mod 4 not dividing m. Choose one Gaussian prime pi over each. There are 2^k distinct z obtained by choosing either pi or its conjugate independently at each prime and multiplying: Gaussian unique factorization gives injectivity. Every product has magnitude R=(prod p)^(1/2), and is a unit mod m (the mod-1 condition is vacuous). Choose k maximal with R<=X/K, for a fixed sufficiently large K. The [prime number theorem in arithmetic progressions](https://personal.math.ubc.ca/~bennett/BeMaObRe-IJM-2018.pdf) gives p_k ~ 2k log k, so log R=(1/2+o(1))k log k and maximality gives k=(2+o(1))log X/loglog X. Skipping finitely many primes does not change this.

Partition the circle into finitely many arcs of sufficiently small angular diameter, then pigeonhole simultaneously by arc and residue mod m. Retain at least c_(delta,m) 2^k products with the same unit residue r and z/R uniformly close to a fixed unit e. We retain the full address (angle and residue) here, not just a radial count. Let w0=(m(1+delta/2)X+b)(1+i). Choose a Gaussian integer v congruent to (b+ib)/r mod m and within m/sqrt(2) of w0/(Re). This is nearest-point rounding in a translated square lattice. It is nonzero for large enough fixed K. For each product in the chosen class,

    |vz-w0| <= mR/sqrt(2) + |w0| |z/R-e| < m delta X/4,

by first choosing the angular diameter small enough and then K large enough. All vz land in the prescribed square, share the norm |v|²R², and are b+ib mod m. Distinct products remain distinct after multiplying by v. Passing from ordered to unordered index pairs costs at most a factor of two. All model sums coincide. Actual integer sums lie in one interval of length 4E, so pigeonholing among at most floor(4E)+1 sums gives the result. The proof keeps the affine term rather than discarding it; arbitrary irrational beta is not covered.

The replay produces 12 unordered pairs of indices in the same prescribed window for a_j=3j²+j, by applying exactly the Gaussian residue-and-angle construction. It uses exact integers for all final membership, residue and sum tests.

### Why this does not give unrestricted coverage

The critical square-root lower bound on A(x)=|A intersect [1,x]| only bounds a_j above by O(j²); the cap also bounds a_j below by a constant times j². It gives no thin-error quadratic approximation on a long interval. The proof shows that any square-root-density counterexample has to keep changing its deviations even on multiplicative index windows. It does not assert a compulsory fluctuation of its counting function outside the stated model.

## 2. A counterexample needs many colors, even to avoid short-gap collisions

Assume that A is B_2[g] (at most g unordered representations of any sum, including doubled points), and that A(x)>=c sqrt(x) eventually. For sufficiently large integer N let H=floor(sqrt(N)). Build a hypergraph on A intersect [1,N]: put an edge on the union of two different pairs with the same positive difference d<=H. Edges have size 3 or 4. Its chromatic number is at least C_(c,g) sqrt(log N). A proper coloring here forbids a repeated short difference within any one color; there is no condition on long differences.

Indeed A(x)<=C_g sqrt(x), by counting unordered pairs with sum <=2x. Choose an integer R sufficiently large that C_g/sqrt(R)<=c/2. For powers x=R^j in [H,N], the shells (x/R,x] are disjoint and each contains m_x >= c sqrt(x)/2 points once x is large. Split each shell into intervals of H consecutive integers, at most 2x/H of them. If there are K colors, Cauchy over the color/interval cells shows that within this shell the number of same-color pairs in a common cell is at least

    (m_x²/(K (2x/H)) - m_x)/2 >= c² H/(16K) - m_x/2.

They are short positive differences. Across all shells and all colors, there are at most KH of these pairs, since each gap and color can occur at most once. If J is the number of shells, summing and dividing by H yields

    K² + K A(N)/(2H) >= c² J/16.

Here J is of order log N and A(N)/H is bounded, proving the claim. Unlike a global partition into Sidon sets, the condition uses only short edges, and the coloring may change with N. Thus a proof that these localized collision hypergraphs admit o(sqrt(log N)) colors along any unbounded sequence of N for a given cap g would settle the corresponding fixed-cap strong Erdős–Turán case. We do not have that coloring theorem; the lower bound may instead help identify why proposed constructions or proofs fail. Compare [Reiher–Rödl–Schacht](https://www.math.uni-hamburg.de/home/schacht/preprints/gSidon.pdf) on generalized Sidon sets with Ramsey properties: one should not assume a fixed general Sidon partition exists.
