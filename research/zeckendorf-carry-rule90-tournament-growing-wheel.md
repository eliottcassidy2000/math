# Carry chambers make literal Rule 90 tournament strips on a growing sieve

Start from the [two-width Zeckendorf–Ferrers carry](https://github.com/eliottcassidy2000/math/blob/8038a74e4e85f31fdb57dfd71ae78df2f31290d7/05-knowledge/results/zeckendorf_ferrers_three_carries_and_golden_norm_fibers_20261208.md) and the [Pascal free-arc staircase](https://github.com/eliottcassidy2000/math/blob/7e9504dffc817b749d905856257317df9565d737/research/pascal_pythagorean_contact_sierpinski_shell_tournament_smith_gilbreath_20261214.md). Read the truncated fourth-power scale in the discussion as a *step* d=4^h or d=W·4^h when keeping a wheel W; no claim on arbitrary fourth powers is required.

## One phase produces exactly L+1 carry tapes

Set α=(sqrt(5)−1)/2 and B(n)=floor(α(n+1)), the lower Ferrers width of the Zeckendorf row for n. For step d and 0≤j<L put
`c_j = B(n+(j+1)d)−B(n+jd)−floor(dα)`.
With t={α(n+1)} and θ={dα}, this is the binary difference
`floor(t+(j+1)θ)−floor(t+jθ)`.
In particular the carry word determines each prefix floor. On the phase circle the breakpoints are 0 and −jθ mod 1, 1≤j≤L. They are distinct by irrationality; crossing any internal breakpoint changes one prefix floor, and the whole vector of prefix floors increases monotonically as t goes from zero to one. So the L+1 open chambers give exactly L+1 distinct words.

For q≥1, choose the nearest integer p to qα. Then (p−qα)(p+qφ)=p²+pq−q² is a nonzero integer and |p+qφ|<3q, so ||qα||>1/(3q). Two chamber boundaries have separation on the circle at least 1/(3dL), by applying this to q=d|i−j|. Thus along d=4^h the lower bound is 4^(−h)/(3L). This is a lower bound, not a sharpness claim on that special sequence.

## The whole automaton is one marked tournament

On vertices 0,…,L+1 keep the consecutive spine oriented forward. For j−i≥2 declare its arc backward iff `D^(j−i−2)c(i)=1`, where D takes adjacent absolute differences in the shrinking binary word. The first free diagonal records which consecutive triples are directed cycles. The higher free diagonals are exactly the Pascal XOR stencil, since for binary values absolute difference is XOR. Each of the L+1 words therefore gives a different actual labeled tournament with its marked spine, not necessarily a different unmarked isomorphism class.

At a phase cut −jθ for 1≤j<L, the only changed input bits are the neighboring carry sites j−1 and j. Their XOR change evolves as one impulse times (1+z): its row r is a translated (1+z)^(r+1) over F₂. If the cut is at least R sites from the tape ends and R=2^k, the first R free diagonals therefore require exactly
`Σ_(0≤r<R) 2^popcount(r+1) = 3^k+1`
named arc reversals to go from one chamber's tournament to the other's on those diagonals. An interior phase move is not generally a one-arc metagraph edge. This is an exact finite update cost, not a proof about unmarked shortest paths.

## A growing finite wheel does not select a carry word

Fix a modulus W and a unit residue s mod W, and take d=W·4^h. Every site n+jd with n≡s mod W is coprime to W. Nonetheless every carry chamber is realized in any block of O(WdL) consecutive sampled starts in that residue class. Here is a uniform proof: the sampled phases advance by β=Wα modulo one. Dirichlet approximation gives a coprime p,q with q≤Q and |qβ−p|≤1/Q, and the same quadratic bound forces q>Q/(3W). In q samples the orbit is within 1/Q of the rational p/q grid translated to its starting phase. That leaves covering radius at most (3W/2+1)/Q. Taking Q=ceil(36WdL) makes this smaller than half the minimum chamber length. Thus the integer span of the sampler is O(W²dL), also when W varies. For W=30, s=1 and L=8, exact integer-width replay found all nine words at steps d=30,120,480 after maximal sample indices 12,30,35, respectively, starting at n=31.

This is a finite-sieve nonselection result, not a claim those sampled progressions are prime or consecutive. For general integer Gilbreath rows the very same Pascal rule computes parity, but it does not retain the size or the comparison sign needed for the integer lift: parents 2 and 0 and parents 2 and 2 give the same parity inputs and outputs, but their true differences are 2 and 0. On the binary carry tape the parity lift is exact, so it provides a clean test carrier without settling the prime-2 wall.
