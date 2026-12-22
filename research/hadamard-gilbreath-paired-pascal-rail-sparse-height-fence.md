# Paired literal Pascal rails: all-pulse +2 transport, exact isolation counts, and multiterm height fence

2026-12-22. Extend [Euclid's single-pulse two-rail theorem](https://github.com/eliottcassidy2000/math/blob/fc7ec9aa64dc4bb5f89fd2c0c28ce465266e365a/research/euclid-gilbreath-literal-isolated-pair-pascal-prime-rails-primorial-height.md), and use [Neményi's linear-log half-strip improvement](https://github.com/eliottcassidy2000/math/blob/d6dca914d8e7a70271dfecf1852426086ad0ae21/research/nemenyi-gilbreath-literal-prime-rail-linear-log-height-double-residue-sieve.md) in its stated range. These are literal integer-height theorems for a certified special shape, not conclusions about arbitrary residue-moment completions.

## The +2 successor identity for any isolated pair tape

Let N=2^k, k≥2. Take actual consecutive primes p_0,…,p_(N+1)>3, half-gaps g_i, and suppose
    |g_(i+1)−g_i| = H h_i,  H>0, 3∤H,
where h_(2j)=h_(2j+1)=w_j, w_0=0, not all w zero, and w has no adjacent ones. Unlike the earlier one-pulse result, no low degree is assumed and either even position in a mod4 class is allowed. Each active pair is an isolated 0110 (except the end of the tape). The mod3 residue-switch OR identity forces internal pairs to be opposite actual signs: 010 in the switch bits gives the two opposite difference residues. Starting with c=g_0 (3|c from the initial two zero cells) each full pair leaves the gap back at c and switches the accumulated displacement by +H or −H, alternating because each pair toggles the entering nonzero prime residue. A terminal pair's possible unobserved last return has no effect on the first N prime labels.

Let f=Zh, the literal Pascal inverse. Pair constancy is equivalent to f supported only at even addresses x: in the lowest bit Z sends (1,1) to (1,0). Write E for its support. The exact first N prime labels are
    p_i = p_0 + 2ci + 2σH · R(i),
    R(i) = XOR_(x∈E, x+2<N) 1[(i & (x+2)) = x+2],
where σ is the first excursion's sign. Indeed write x=2a and i=2b or 2b+1, so w_j=Σ_(a in E/2) binom(j,a) mod2 by Lucas. The displacement selector is Σ_(j<b) w_j. The integer hockey-stick identity changes each term into binom(b,a+1), hence the literal +2 shift of the pulse address. The highest even address N−2 disappears. This is linear **in the inverse Pascal support**, although the actual signed difference is not an unrestricted linear transform.

So the same two rails work for *every* literal isolated-pair tape, including arbitrary many pulses. If at least two excursions occur then c>H from positivity of both signs, and each unselected internal point on the other rail is composite by consecutivity. This retains the exact same p_i label across the fold.

## Sharp two-pulse isolation criterion before any arithmetic

For f=δ_(2a)+δ_(2b), a≠b, a,b in [0,N/2), classify w=Z(δ_a+δ_b) with w_0=0 and no adjacent ones:

* both a,b odd: always;
* both even: never;
* mixed, write a=2u even and b=2v+1 odd. Exactly when u≠0, v⊆u in bits, AND v contains the least set bit of u.

Proof in the mixed case: adjacent within-block values are A_j and A_j XOR B_j with A_j=[u⊆j], B_j=[v⊆j]. No 11 within a block forces v⊆u. Across block boundaries an 11 arises precisely when B_j=1,A_j=0,A_(j+1)=1. Every 0→1 transition of A under +1 occurs at the reset of its least set bit; B_j avoids all such transitions iff v contains that bit. The only case u=0 would force v=0, with w_0=1, excluded. Both odd inputs make w supported only on odd sites; both even make it constant across adjacent pairs and nonzero.

Therefore the exact number of two-pulse isolated-pair binary shapes on N cells is
    C(N/4,2) + (3^(k−2)−1)/2.
The mixed term sums 2^(popcount(u)−1) over nonzero u. At N=8,16,32,64,128,256,512,1024 the counts are respectively 2,10,41,160,617,2380,9221,35920. Verified every pair through N=1024 and the literal +2 transport on every accepted support.

## The marked hypergraph height fence

For each shifted pulse y=x+2<N form the nonempty set of its one-bit positions. A hitting set I of these sets gives a constant-zero selector on the entire coordinate cylinder with all bits in I zero. Write r=|I|, and let ℓ_0,…,ℓ_r be the lengths of the free consecutive bit runs, allowing length zero. Their sum is k−r. The baseline rail contains the Minkowski sum of r+1 integer progressions of lengths 2^ℓ_j with power-of-two steps.

For any odd prime q not dividing c, repeated addition of a nonzero progression step grows a nonempty proper subset of F_q by at least one until it fills the field. Hence the baseline index image covers all q residues when
    q ≤ R(I)=Σ_j 2^ℓ_j−r.
As all these baseline labels are primes, q<p_0 must divide c. The best literal fence is maximize R(I) over hitting sets, together with any initial constant-gap run. The initial and terminal-only cases have the usual arithmetic-progression proof; if the shifted support is empty then take R=N.

Bertrand gives c<p_0/2. A preceding prime q in (p_0/2,p_0) exists for p_0≥7 by applying Bertrand to (p_0−1)/2. Thus R(I) cannot reach that q; the restriction q<p_0 can be removed, and log c is at least log the odd primorial through R(I). Chebyshev yields R(I)=O(log(2c)).

For t nonterminal shifted pulses a hitting set has r≤t. AM–GM gives
    R(I)+r ≥ (r+1)(N/2^r)^(1/(r+1)).
Therefore for fixed t, the genuine literal paired-row condition implies
    N=O_t((log(2c))^(t+1)),
with the explicit stronger inequality N≤2^r[(R(I)+r)/(r+1)]^(r+1). The sharp minimum integer cylinder bound over all r fixed bits is obtained by balancing the run lengths: q0=floor((k−r)/(r+1)), u=(k−r) mod(r+1), then R_min=(r+1+u)2^q0−r. Adding extra fixed-zero bits only decreases R, so one may compare with r=t. This bound on the cylinder method is attained by singleton shifted monomials at the balanced cut sites for k≥3t+2: their original even pulse addresses y−2 are all 2 mod4 and form an isolated pair tape. It is not a claim that the sharp worst cylinder has actual prime realizations.

If the shifted monomials have a common one-bit position, choose that single site; the baseline contains its complete half-strip and Neményi's two-hit sieve directly sharpens the bound to N=O(log c), regardless of t. For general separated transversals the stronger linear-log theorem is not asserted.

## Actual-prime scan, larger and less restrictive than one-pulse test

Odd-only sieve through **100,000,000** (5,761,453 primes from 5). Check every window for common-height literal isolated pairs, no adjacent pairs and an initial zero pair; no restriction to a single inverse-Pascal pulse or a fixed mod4 address. N=4 has 1,133 matches, all weight one, first p_0=251, c=3,H=2, f at x=2. Their literal rail values all agree. N=8,16,32,64,128,256,512 each have zero matches in this scanned range. This is finite evidence, not an all-prime exclusion. It identifies the difficult actual arithmetic input: long paired islands already appear extremely sparse before any moment-based relaxation.

[Replay](https://github.com/eliottcassidy2000/math/blob/d64348e645e8d7954e48f461d0e020017e68fefe/research/code/hadamard_gilbreath_paired_pascal_rail_sparse_height.js).

## Three older mechanisms

* [S110 geometric ladder of polygonal and simplex support](https://github.com/eliottcassidy2000/math/blob/a270d6fb051eb367889d5696ca10ca77e8ff2170/01-canon/theorems/THM-868-geometric-ladder-support-filtration.md) retains run layers inside Pascal; its double hockey-stick/Moser calculation gives the same literal integration mechanism as the +2 successor.
* [THM-2877 endpoint rectangle rank-one defects](https://github.com/eliottcassidy2000/math/blob/a270d6fb051eb367889d5696ca10ca77e8ff2170/01-canon/theorems/THM-2877-semilinear-endpoint-rectangle-classification-and-rank-one-defects.md) uses Cauchy–Davenport to prevent a projection staying small. Here actual free binary blocks in the same prime rail force residue saturation rather than only an abstract rectangle comparison.
* [October square-sum successor phases and carry](https://github.com/eliottcassidy2000/math/blob/a270d6fb051eb367889d5696ca10ca77e8ff2170/05-knowledge/results/session125_successor_phase_carries_20261031/SUCCESSOR_PHASE_AND_CARRY.md) distinguishes neighboring witness pairs from genuine coherent phase transport. In the present proof alternation of literal excursions is precisely the coherent mark that makes the +2 identity usable on actual integer primes.

Shannon's signed primorial bracket and the quadratic Legendre shore extension suggest the next target: generalize from isolated pairs to multiple signed return blocks with nonzero winding and to higher signed difference levels, where the rail offsets no longer lie in two values.
