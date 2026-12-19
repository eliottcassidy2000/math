# Zeckendorf chambers at the typical dyadic scale, and an exact Gilbreath color transfer

The [growing-wheel result](./zeckendorf-dyadic-sandwich-growing-wheel-chamber-sieve.md) protects every carry chamber using the lower bound of order 4^(-K). A different question is how much of the board actually needs that resolution. Most chambers can instead be sieved nearly up to the 2^(-K) scale. There is also a limiting discrete gap law in total variation, and a precise obstruction to proving a Gilbreath statement using the resulting sieve plus XOR colors alone.

## 1. A finest-cell model with exact carry labels

Set α=(sqrt(5)-1)/2. Include the interval endpoint as level zero on the phase circle (α-1,α] of length 1. The named cuts at level i are E=(α-j)/2^i, modulo 1, for 0≤i≤K. Write N=2^K and use z=NE-α on the circle of length N. If h=K-i, the cut grid is exactly

    z ∈ (2^h-1)α + 2^h Z   (mod N).

Thus the h=0 grid gives all integer seams. For h≥1 let a_h=floor((2^h-1)α) and b_h={(2^h-1)α}. Every level-h cut is at the same interior position b_h in precisely the bins with labels r ≡ a_h mod 2^h. Irrationality makes the grids disjoint. Each bin can be filled by sorting its named cuts; subdivision does not require matching separate unordered shape lists. The level-zero cut in the original phase was the single interval endpoint, so circular gaps and original chamber lengths agree, including the two original endpoint chambers.

**Limit law.** Choose a Haar-uniform binary address R in Z_2. In [0,1] put 0, 1 and the points b_h for which R ≡ a_h mod 2^h. Write G(R) for the multiset of successive gaps, with multiplicities. Then the distribution of N|J| for a uniformly chosen chamber J converges in total variation with error O(2^(-K)) to

    ν(B) = (1/2) E[# { g ∈ G(R) : g ∈ B }].

This is a discrete intensity law, not the law of a uniform point of the phase circle. Indeed E[#G]=1+Σ_{h≥1}2^(-h)=2, and E[Σg]=1, so the limit has mean 1/2. The uniform-point law is 2g·dν(g). To prove the rate, couple R mod 2^K to a uniform finest bin at level K. The expected number of cuts inserted beyond K is 2^(-K); each insertion changes the counting measure by at most three in variation norm. Finite normalization is 2-2^(-K) instead of 2. This argument also preserves the names of both cuts if base-bin boundary endpoints are labelled by their left/right side. Almost surely only finitely many cuts occur in the bin.

## 2. The fourth-power bound is a worst-case certificate, not the sieve scale for most chambers

For 0<t<1, the fraction of chambers with N|J|<t is O(t), and their total phase length is O(t²), uniformly in K. In the old coordinates two levels i<j have separation at least

    ||(2^(j-i)-1)α||/2^j ≥ (1/3) 2^(i-2j).

Here the lower bound follows by taking the algebraic norm of the nearest-integer approximation to mα. Consequently a short gap requires i ≤ 2j-K+log₂(3t). Same-level pairs cannot be short. For each admissible i,j there are O(2^i) close pairs: fix an i-cut and use j-spacing ≥1/N. Sum the geometric series first in i then in j to obtain O(tN). The proof also gives zero short gaps below a constant multiple of 1/N in *normalized* units, which is the old 4^(-K) bound in phase units. No assertion that this worst-case lower bound is attained is needed.

**Sieve consequence.** Fix 0<δ<1 and K≤(1-δ)log₂X. All but O(X^(-δ/2)) of the chambers by number, and all but O(X^(-δ)) by phase mass, have the following uniform estimate for the six forms 2u±1,4u±1,8u±1 on X/2<u≤X. Screen by all primes up to z=exp(sqrt(log X)); the count in chamber J is (1+o(1))(X/2)|J|V(z), with the usual six-form Euler product. At z=X^β for sufficiently small fixed β=β(δ)>0 there is a uniform positive lower bound of the same order.

In fact discard only |J|<X^(-δ/2)/N, so X|J|≥X^(δ/2). The rotation discrepancy from the growing-wheel note is O(d log X) per seed residue modulo d. For fixed sieve dimension m and D=X^(δ/8), summing the weighted remainder costs O_m(D² log^m(2X)); this is negligible against X|J|V(z). The fundamental lemma gives both claims. The same argument works for any fixed admissible system of nonconstant integer linear forms with positive leading coefficients and distinct rational roots: the number of forbidden residues is m outside finitely many primes, and the contribution at excluded primes is a fixed positive constant.

## 3. Exact transfer to local XOR, not to prime adjacency

A chamber label can retain the parity of floor(2^i E-α) at each observed level i≥1, after choosing the cut-open original interval. Moving across a named internal cut flips exactly that level's bit. On the ordered chamber list, the forward binary difference D=1+S (S is the forward shift) is precisely the tape of single-bit edits. For any r≥0, D^(2^r)=1+S^(2^r): a long comparison needs its two endpoints if the entire mark is kept. Taking three chosen level bits at a time gives an explicit rooted K4 model: fix the orientations of the three leaf arcs and use the root star for the three bits. Then a cut edits the same named arc in both pictures. Forgetting the root or retaining only a metagraph isomorphism class is not asserted to invert that edit. Compare the [affine parity-cube obstruction](https://github.com/eliottcassidy2000/math/commit/e591eeb045e54fe9b907d4189a397488a9f1f3e0). The marked cut list remains attached to the binary evolution.

Now let q_0<...<q_(m-1) be odd inputs and let c_i=(q_i-1)/2 mod 2. Define the Gilbreath array on just this odd tail by repeatedly taking adjacent absolute differences. Divide every positive-depth row by 2 before reducing mod 2. Its depth-t colors are exactly D^t c for t≥1. The sign of a difference disappears mod 2, but the factor of 2 and the original exceptional input 2 cannot be silently discarded. On the staggered lattice, the two adjacent parents of D are the two Rule 90 neighbors. This is the same algebra as the tournament star, with **different** geometry: here the shift is along named input sites, not along phase chambers.

**Rough-pattern realization.** Every binary seed word c occurs, at a polynomial sieve level, in every surviving carry chamber of Section 2, as the marked color word of an increasing odd *rough-candidate* tuple. Choose a fixed Q divisible by 4 and by every odd prime ≤m. Choose fixed increasing b_i all 1 modulo the odd prime factors of Q, and b_i ≡1+2c_i mod 4. Take q_i=Qu+b_i. These forms are admissible: primes dividing Q remove no residues and any prime outside Q exceeds m. They have distinct roots, so Section 2 applies with dimension m. Division by 2 and reduction now give exactly the prescribed finite Gilbreath XOR triangle, without losing the original carry chamber.

Thus even named, growing Zeckendorf chambers plus a polynomial local sieve can coexist with **every** finite Gilbreath tail parity pattern. A proposed exclusion must still involve a feature not captured by those observations, for example the constraints that the inputs are actual consecutive primes, or an integer comparison mark that remains attached across differences. The result does not produce prime tuples, disprove Gilbreath, or compute an a priori bound on the marked height for prime tuples.

## Archive cross-checks

- [Higher-power support and Collatz address sensors](https://github.com/eliottcassidy2000/math/commit/a50ce11a8f04785ecd95b9ba0d6ae37a6ba63b49): use a power to calibrate what the marked observer really reads. Here 4^(-K) is the product of two dyadic losses, not a fourth-power residue law.
- [Signed Pascal extrema and Ferrers skylines](https://github.com/eliottcassidy2000/math/commit/f83bc9c19c03b731e623e6e0ff70951b8c510cdd): distinguish the ordered height register from its binary shadow; the absolute-value signs are not reconstructed by the Pascal stencil.
- [Gilbreath startup XOR packet](https://github.com/eliottcassidy2000/math/commit/a9bd74f9823e5866cfc4daf3db2d60962fbe2c03): a small physical observation bank is a statement about a marked source; here the auxiliary sieve supplies all binary words, not a small allowed bank for primes.

## 4. Combine the chamber improvement with an exact integer transfer

[Euler's concurrent result](https://github.com/eliottcassidy2000/math/blob/c8b0a31ee43814e990e6189e7844c32c9b729b98/research/euler-zeckendorf-typical-chamber-and-xor-ferrers-wall.md) independently obtains the elementary typical-depth gain and computes the exact marked-cut merger time on the cyclic strip. [Hadamard's result](https://github.com/eliottcassidy2000/math/commit/b4a35b7feed001ec78ed42ba69f80a6068640008) upgrades the sieve to **all** chambers at that depth using the Subspace Theorem. The exact shortest normalized gap is min_(1≤h≤K)|| (2^h-1)α ||: the pairwise separation bound has this value, and a level h attaining the minimum has a cut that close to a neighboring finest seam. No intervening cut could make a smaller gap. For S={∞,2}, apply the S-adic Subspace Theorem using forms x, y-αx+αz, z at infinity and the coordinate forms at 2 to (2^h,y,1), with y nearest to (2^h-1)α. The product is at most |y-α(2^h-1)|. No proper rational subspace can contain infinitely many of these vectors since y/2^h tends to irrational α. Hence the minimum is ≫_ε 2^(-εK) for every ε>0. Taking ε=δ/2 gives the same sieve remainder estimate with no discarded chambers, though without an effective chamber-spacing constant from this proof.

An integer version of the rough-pattern construction lands in **all** these marked chambers. Start with any fixed strictly increasing even list b_0,...,b_(m-1). Let P be the product of odd primes ≤m and set q_i=2Pu+1+P b_i. These forms are admissible: primes dividing 2P divide no value, and larger primes remove at most m classes. At every positive depth, the absolute-difference row of q is P times that of b, with exactly the same signed comparisons. Since P is odd, the divided-row parity also agrees. Thus even the integer **shape up to one odd dilation**, not just the XOR shadow, is freely realizable in every chamber by bounded almost-primes. This does not fix the unscaled magnitudes or realize the exceptional first prime 2. A successful prime argument must use additional information, even if it retains all the signs.

[Shannon's affine Farey construction](https://github.com/eliottcassidy2000/abstract-structures/blob/f0f535770b0def05218aa29c3a64cf98a5296b31/research/shannon-gilbreath-sharp-quarter-scale-farey-carry-chambers.md) really does have order-4^(-K) shortest sign cells; that is a different partition. Its marked two-arc refinement complements the construction above.
