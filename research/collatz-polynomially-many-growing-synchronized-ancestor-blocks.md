# Polynomially many growing synchronized ancestor blocks at every large scale

2026-12-26. The [two-move regular-language transfer](https://github.com/eliottcassidy2000/math/commit/ec60259befafd7f54fe2bfb0bc2c8179661c93d9) sends a fixed synchronized interval into any desired cone. Here the block length itself grows, and the count remains polynomial with only a subpower loss. We use the [fixed-displacement Haar deadline theorem](https://github.com/eliottcassidy2000/each-problem/commit/95bcc4d23975cab2104638ee1f85eb38b76e7d62) and the [strict physical frontier](https://github.com/eliottcassidy2000/math/commit/bec04856c5aa824936240800c9688fda5f45d531). Ordinary Collatz convergence is not assumed.

**Theorem.** There is an absolute c>0 such that for every fixed positive integer w coprime to3, all sufficiently large X contain

    ≥ X^(p−o(1)) disjoint intervals of consecutive positive integers
    of length L=floor(c sqrt(log log X)),

where p=.862502109149... is the independently certified physical inverse exponent. Every integer in every interval reaches w with all ordinary intermediate values at most X and within O(log X) ordinary iterations. All L members of an individual interval hit w at exactly the same shortcut time and same cumulative odd count, hence also the same ordinary time. The O/o constants may depend on w; the block length constant c is absolute. Every starting value can furthermore be taken ≥X^(1−o(1)). No claim is made that different blocks have the same deadline. Any stronger checked odd-unit frontier exponent can replace p.

## 1. One exact cylinder for a growing length

The d=1 Haar failure probability at time t is ≤C/√t (enlarge C to handle small times). By translation invariance and the union bound over L−1 adjacent pairs, choose integer t=ceil(C0 L²) with absolute C0 large enough that (L−1) C/√t<1. Then some literal residue r0 in [0,2^t) gives a synchronized L-site interval x,...,x+L−1 for every x=r0+2^t z. Their equal cumulative odd count is some s≤t, and their common endpoint is

    y=y0+3^s z, y0=T^t(r0).

For L≥2, s≥1 since distinct purely even starts cannot meet. Mod3, y0 is a unit by the last odd term of the shortcut intercept. Also L≤2^t: two starts of distance 2^t have identical parity word and endpoint difference 3^s, so cannot synchronize within t. The event was chosen by actual parity cylinders; no assumption on independent adjacent pairs.

## 2. Transport the SAME interval to many odd frontier endpoints

Choose C_X=100·3^t·2^(2·3^(s−1)+2) and Y=X/C_X. Take any odd unit m in the physical inverse frontier for target w with all heights ≤Y. The previous theorem supplies ≥c_w Y^p distinct m, all m≥c_1Y (the first-exit cutoff), and bounded ordinary time O(logY). Let P=2·3^(s−1). Since2 generates the unit group modulo3^s, choose the unique 0≤e<P such that

    2^e m≡ y0 mod3^s.

Set y=2^e m, z=(y−y0)/3^s, x=r0+2^t z. For large X the frontier m is much larger than y0 (y0≤2·3^t), making z≥0. All L starts land at y in t shortcut steps, halve e times to m, and then reach w. Each x is a literal positive integer.

The map m→y→x is injective because m is odd, so odd part of y recovers m. All x lie in the same residue mod2^t; since L≤2^t, their intervals are pairwise disjoint. There is **no multiplicity penalty** for this block transport.

The height on the initial shortcut segment is at most (3/2)^t(x+L+3) (use T(n)+1≤(3/2)(n+1)), hence also at most twice that on intermediate ordinary odd values. The chosen conservative C_X and bound x≤2^t (y/3^s+1) ensure it is ≤X; the subsequent halvings and original frontier paths also meet this cap. The initial ordinary time is t+s≤2t, then e halving steps, then O(logY) from m. The initial odd counts and all subsequent trajectories agree within each block.

## 3. Uniform large-scale estimate

Choose c small enough that C0 c² ln3<1/2 (natural logarithms). For L=floor(c sqrt(log log X)), t=O(log log X) and P≤2·3^t=O((log X)^(1/2)) after modest rounding constants. Thus

    ln C_X=O(3^t)=o(log X),     Y=X^(1−o(1)).

The count ≥c_wY^p becomes X^(p−o(1)). Since x=(2^t y−C0')/3^s with fixed-cylinder intercept bounded in terms of t and y≥m≥c_1Y, we have x≥c_2(2/3)^tY=X^(1−o(1)). And the extra native time 2t+e=o(logX), as claimed. The constants are effective if the fixed-displacement and frontier constants are specified; no claim they are numerically competitive.

## 4. Consequences for an actual counterexample

If some positive integer fails to reach1, after its first odd step it reaches a fixed positive 3-unit w whose entire forward orbit also fails. Hence for every sufficiently large X, among [1,X] there are X^(p−o(1)) disjoint blocks of length floor(c sqrt(log log X)) consisting entirely of nonconvergent integers, and all members in each block share a physical landing at w. The basin of1 also has that many convergent blocks of the same growing length.

In particular Collatz is equivalent to the following **sub-sqrt-loglog gap** criterion: if G(X) is the longest consecutive run of nonconvergent integers in [1,X], then G(X)=o(sqrt(log log X)). The implication from any counterexample is the quantitative block theorem; the converse under Collatz is trivial. Even a fixed bound on convergence gaps is sufficient, as in the simpler thick-basin theorem. This is a statement about actual integer blocks, not a positive-density lower bound; X^(p−o(1))L may still have zero density.

Connections: [paired fixed-displacement Haar deadline](https://github.com/eliottcassidy2000/each-problem/commit/95bcc4d23975cab2104638ee1f85eb38b76e7d62) gives finite adjacent block certificates; [physical frontier](https://github.com/eliottcassidy2000/math/commit/bec04856c5aa824936240800c9688fda5f45d531) gives the quantitative ancestor bank; [regular-language transport](https://github.com/eliottcassidy2000/math/commit/ec60259befafd7f54fe2bfb0bc2c8179661c93d9) provides more flexible time/prefix steering for fixed lengths. The older [near-AP free-gap lemma](https://github.com/eliottcassidy2000/math/commit/fc5e928aeb760dffeca6c0c0765fca5e5576f312) likewise retains physical intervals. The present construction needs only power-of-two lifting of a named common endpoint and odd-part injectivity; no global convergence or unproved prime estimates.