# Gilbreath Rule90: exact joint origin–debt entropy on Mersenne depths
2026-12-22. Extends the independently audited zero-pressure continuum gasket argument of Hardy/Parmenides and [Hadamard's exact global debt entropy](https://github.com/eliottcassidy2000/math/commit/f666abf4d7ab9a60f9be3aa560069349e82a7f90). Distinguishes a named raw ancestor from the union over origins. Deterministic path geometry and conditional independent-Cramér estimates only.

## The joint law
Consider all N-step positive-coordinate lattice paths from (0,0) to (a,N-a). Let C_N(a,z) count those with at most z inactive visits (source excluded), inactive iff coordinate bitwise AND is nonzero. Let a/N→alpha, z/N→delta, 0<=delta<=1. Put beta=min(alpha,1-alpha), and binary entropy H2 in bits. Then
 limsup (log2 C_N(a,z))/N <= f(alpha,delta)
 = delta H2(min(1/2,beta/delta)),     delta>0,
 with f=0 at delta=0 (empty counts permitted). This is strictly sharper than min(H2(alpha),delta) when beta<delta/2 and both parameters are nondegenerate.

There is an exact finite lower bank if the endpoint is active, a&(N-a)=0:
 C_N(a,z) >= binom(z,min(a,N-a,floor(z/2))).
In particular equality at the exponential scale holds at EVERY named origin on N=2^k-1 (all endpoints active), for all convergent alpha,delta. It also holds on arbitrary depths for endpoints with min(a,N-a)<=floor(z/2), without activity at the endpoint. No extra parity condition.

## 1. Upper: the outside-time entropy also pays for the actual displacement
Use [Parmenides's zero-pressure proof](https://github.com/eliottcassidy2000/abstract-structures/blob/e0cb6085503ea22379555b5b9b80b8db1c9517ed/research/gilbreath-rule90-zero-critical-dyadic-exit-pressure.md) for the geometric tangent lemma: a monotone Lipschitz curve on the closed carry-free gasket has at least one coordinate derivative zero at almost every gasket time. This follows by differentiable density-point blowup to a segment in the periodically tiled gasket; the latter contains no positive-slope segment, as its dyadic horizontal crossing forces the other coordinate to be dyadic and then clashes with its approaching bits. The earlier proof charged H2<=1 outside the gasket. Retain the two directional integrals instead.

Scale time and space by N. For non-dyadic N normalize the gasket by L/N where L is the next power of two strictly exceeding N (factor in [1,2]); all active lattice sites lie in this scaled gasket. Along subsequences the factor converges, and polygonal paths have uniformly convergent subsubsequences by compactness. The limit gamma has sum of coordinates equal time, derivative (p,1-p), and endpoint (alpha,1-alpha). On the limiting scaled gasket H2(p)=0 a.e. by axis tangency. The outside-time set O is relatively open. Any compact subinterval of it is a positive distance from the gasket, hence all approximating lattice sites there are inactive eventually. Approximation from inside shows tau=|O|<=delta.

Write u=integral_O p. By monotonicity and endpoint, 0<=u<=alpha and 0<=tau-u<=1-alpha. Jensen gives
 integral_0^1 H2(p) = integral_O H2(p) <= tau H2(u/tau).
The maximum over this rectangle/tau constraint is tau H2(min(1/2,beta/tau)). It increases in tau: equal to tau until tau=2beta, and beyond that derivative -log2(1-beta/tau)>0 (when beta=0 it is identically zero). Therefore integral <= f(alpha,delta).

To convert to a count, in a fixed small uniform tube around gamma, use a finite time partition. For each fixed pair of grid endpoints in a time block of length l, there are binom(l,r) words, r its first-coordinate increment. Endpoint choices cost only polynomially many configurations (fixed partition). The partition averages of p give sums converging to the entropy integral; make the mesh fine and the tube sufficiently small to bound each count by 2^(N(f+epsilon)) times polynomial. Compactness and the lower semicontinuity of outside-time measure under uniform convergence show all limit paths with the constraints satisfy the same bound, so a finite tube cover yields the uniform limsup. This is the ordinary endpoint-counting part of the prior zero-pressure proof with a two-coordinate budget, not a new claim about random height paths.

## 2. Lower: one variable block inside a forced carry-free word
At an active endpoint a&b=0, the unique backward active-parent route removes the coordinate of smaller 2-adic valuation. Once the least remaining set bit 2^j is assigned to one coordinate, that whole block of 2^j decrements occurs on that coordinate: it stays the lower-valuation one until that bit is exhausted. Reverse the route. The forward active word is a concatenation of runs with block lengths the set-bit powers of N in decreasing order, each labeled by the coordinate owning that bit. (Adjacent equal labels can fuse runs.) The largest bit H_N is greater than N/2 except N a power of two when it is N. It belongs to the majority coordinate; all minority bits reside in smaller blocks.

Let A=min(a,b), 0<=z<=N. We can find a consecutive window of z steps in this active word having exactly min(A,floor(z/2)) minority steps.
- If A<=floor(z/2), its largest bit h<=A; all minority steps occur in the terminal subword of length at most 2h-1<z (A=0 trivial). Thus the last window contains them all.
- If A>floor(z/2), first window has at most floor(z/2) minority steps because the initial majority block has length >N/2 (N=1 separately trivial). There is a window with at least ceil(z/2) minority steps: if largest minority bit h>=ceil(z/2), include that many of its contiguous block (any window of length z can be extended around that block or subblock). Otherwise the last z-window contains ALL minority steps because 2h-1<z, and A>=ceil(z/2). Slide a window from the first to the indicated one; its minority count changes by at most one per step, so a window with exactly floor(z/2) exists (if z=0 trivial).

Now arbitrarily reorder the chosen z-step block with the same horizontal/vertical multiplicities. Every prefix and suffix cell outside the modified block stays exactly the original active cell, since start and end of the block are unchanged. At most z cells can become inactive. All binom(z, min(A,floor(z/2))) distinct words reach the specified endpoint. This realizes the entropy upper bound asymptotically for each active endpoint, including the whole Mersenne row. For arbitrary nonactive endpoint near the boundary A<=floor(z/2), take the initial N-z steps all along the majority axis and then any z-step word with A minority steps. Same lower count. It is not asserted that the more interior nonactive endpoints attain the upper bound.

## 3. Cramér rate corollary for the named origin
Apply the honest fixed-path parity receipt from [Euclid's zero-hole analysis](https://github.com/eliottcassidy2000/math/blob/3c91690d5368431def3fd1a59bd5af220a3be384/research/euclid-gilbreath-rule90-zero-hole-debt-sharp-interior-excursion-rate.md). In the independent geometric Cramér model the sibling parity sum of a fixed path has uniform Chernoff lower-tail rate log 2 - H(u) in nats, up to o(n). The selected positive apex path has initial source height equal to final height plus actual sibling charges. The joint entropy bound implies a liminf rate on scale n/log n of at least 2u where H2(u)=1-f(alpha,delta) on the lower branch; for origin windows use the maximum f over the window. Take max with the universal .293815 lower rate.
Examples (alpha,delta), previous min-entropy rate -> new:
(.01,.20): .668494 -> .720090;
(.025,.20): .526134 -> .616747;
(.05,.20): .486008 -> .534849.
These are conditional failure subevents; no claim that the matching geometric lower bank supplies height realizations. The difficult high-debt selected paths in macroscopic interior remain.

## Finite checks
The block-window constructive lemma can be tested without enumerating the exponentially many paths. Exhaustively replayed every N<=512, every active endpoint a, and every window length z=0,...,N, using the decreasing-bit word and its cumulative minority count. All 6,726,050 exact window checks found the prescribed target. The proof above is exact for all N and z.

## Three fresh archived mechanisms
- [March depth-width-carry obstruction](https://github.com/eliottcassidy2000/math/commit/e11da966cd2538635e38482ea1370cfc5109e58a): retain depth and actual block width independently; here origin displacement and zero-debt time cannot be bounded by two unrelated maxima.
- [March multiscale fractal adaptive compressor](https://github.com/eliottcassidy2000/math/commit/cad91294f32d445719791c5af384091971de71f0): only one local block needs free coding, while the rest of the active word is forced even at a prescribed endpoint.
- [THM-3026 forced-active block rows](https://github.com/eliottcassidy2000/math/commit/2d9e82947254443675b48b5d209279ed193f1a01): sparsity cannot be equated with absent rows; here active time may be extensive but carries no continuum step entropy.

No numbered Erdős claim or actual-prime assumption.
