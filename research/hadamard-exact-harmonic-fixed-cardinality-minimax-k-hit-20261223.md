# Exact finite multiscale minimax via fixed-cardinality sampling
2026-12-23. Follow-up to Shannon's independent rate minimax https://github.com/eliottcassidy2000/math/commit/613b6133c5756366bd9e18742a29ad8996c84d28. Roots: balanced matching refresh/Lucas, anchored denumerant corner, anonymous fiber moment partitions.

Unknown fixed support size s∈{k,...,N}. Rather than sampling sites independently at a random rate, choose an integer sample size t and then a uniformly random t-subset. The sharp finite minimax probability of hitting EXACTLY k support locations is
v=1/[k(H_N−H_(k−1))].
Optimal sample-size law is unique: Pr(t)=1/[t(H_N−H_(k−1))] for k<=t<=N, zero otherwise. This closes the finite harmonic bound exactly under this access model, rather than asymptotically.

Proof: hypergeometric hit H(s,t)=C(s,k)C(N−s,t−k)/C(N,t) is symmetric in s,t. Divide by t, use symmetry:
H(s,t)/t = C(t−1,k−1) C(N−t,s−k)/(k C(N,s)).
Sum over t=k..N. The numerator counts all s-subsets by their kth smallest element t, hence sum= C(N,s). Therefore Σ_t H(s,t)/t=1/k for every s>=k. Choosing harmonic t gives constant success v. Symmetry supplies a dual harmonic distribution of hidden support sizes, bounding every mixed sample-size strategy from above.

Uniqueness: H(s,t)=0 when s+t>N+k, and entries on the reversed diagonal s+t=N+k are positive. Hence the square matrix on s,t=k..N is nonsingular (reverse columns, triangular). Since all dual weights are positive an optimum must attain exactly v against every s, determining its weights uniquely. Samples t<k can never hit k and do not occur in any optimum. Even allowing arbitrary subset distributions cannot improve the worst case: symmetrize by relabeling N sites, preserving noninferior minimum. The distribution of named subsets need not itself be unique, but the cardinality law of every optimal symmetric strategy, and indeed of every optimum by averaging adversary over uniform supports, must be harmonic.

Strict difference from independent Bernoulli rates: for N>k, an optimal law must have positive mass at t=k and zero at t=0. No mixture of Bin(N,p) realizes it: zero probability of t=0 forces p=1 almost surely. Thus Shannon's independent-rate model has strictly smaller finite optimum, although its asymptotic constant agrees. The exact repair is to retain the named total cardinality instead of an independent-site approximation. This is a useful test for multiscale prime-wall or collar requests where selecting a fixed number of physical sites is allowed; no statistical independence of primes is assumed.
