# Hidden square masks on consecutive rough Gilbreath tapes

[The marked shape construction](https://github.com/eliottcassidy2000/math/blob/a530c8c0a35840568edeff47be878d01c13be06e/research/zeckendorf-ferrers-typical-chambers-and-gilbreath-color-transfer.md) keeps comparison signs and [Euler's CRT blockers](https://github.com/eliottcassidy2000/math/blob/75607885bf8fb35ca1d6b9b6118df144f1c2c4a5/research/euler-gilbreath-rough-adjacency-in-every-carry-chamber.md) make the named points consecutive in the sifted pool. The new question is whether the carry phase can see *where inside that consecutive tape* an independently planted composite factor occurs.

## Same chamber count for every hidden mask

Let 0=h_1<…<h_m be any fixed admissible set of offsets: they omit a residue class at every prime. This covers any prescribed increasing finite integer shape after a fixed dilation, which can be odd if the offsets already include the even-scale factor (i.e. are twice the half-gap cumulative sums). For each undesired offset between the ends, choose a distinct guard prime greater than h_m and put u in the residue that makes that offset composite. Let W be the fixed product of these guards. Every guard avoids every desired site. For X large enough, all guards are below the cutoff z.

Choose distinct primes q_1,…,q_m in (z,2z]. For a mask A, require
- for i in A, u+h_i ≡ q_i² mod q_i³;
- for i not in A, choose one residue modulo q_i³ whose reduction modulo q_i avoids *all* the desired sites.

At an active q_i no other desired site is divisible by q_i, since q_i exceeds the span. Thus, across the desired tape, the preselected prime q_i appears exactly to valuation two at site i for i in A, and nowhere for i not in A. This does not assert anything about other prime factors of the unmarked sites. The total CRT modulus G=W product(q_i³) is the **same for every mask**. The residues of u modulo G are different, but every residue gives exactly the same prescribed roughness density at primes up to z: the guards miss the desired sites and the q_i are all above z.

Use any carry chamber J of length at least X^(−1+ε) in the phase {α(u+1)}, α the golden rotation. This includes the original and evolved Ferrers chamber models whenever their width guarantees reach the given scale. Set ρ(p)=#{−h_i mod p} and V_W(z)=product_(p≤z,p∤W)(1−ρ(p)/p). At z=exp(sqrt(log X)) the count in any one of the selected mask progressions of seeds in (X/2,X] with phase in J, and with all named points z-rough, is

    (1+o(1)) (X/2G) |J| V_W(z),

uniformly in the chamber and mask. In particular for counting samples over the union of the mask progressions the prescribed masks are asymptotically equiprobable **in every chamber**. The all-on mask yields a tape made entirely of composites, consecutive even in the growing sifted pool, with exactly the same carry/shape/parity information as all the other masks. For z=X^β with a sufficiently small fixed β>0 depending on ε and m, the same argument gives a positive lower bound comparable to the displayed main term, with each retained value having O(1/β) prime factors counted with multiplicity.

## Keeping the growing modulus in the error

For squarefree d coprime to G supported on primes ≤z, CRT intersects the selected G-progression with ρ(d) progressions mod Gd. The golden rotation interval count on each of these has error O(Gd log X), by the quantitative progression lemma of the [growing carry sieve](https://github.com/eliottcassidy2000/math/blob/41687579f318080982e4c11b93888a40460c3c00/research/zeckendorf-dyadic-sandwich-growing-wheel-chamber-sieve.md). Summing absolute errors up to D yields O(G D² log^m(2X)). The comparison main term has size at least X^ε V_W(z)/G, with V_W(z) comparable to (log z)^(-m) for the fixed pattern. Take D=X^(ε/8). At subexponential z we have G=X^o(1); the dimension-m fundamental lemma gives asymptotic constant 1. At polynomial z, take β small enough that 3mβ<ε/16 and log D/log z is above the threshold for a positive lower-sieve constant. The error is then negligible in both regimes. Wraparound chambers split into at most two intervals without changing the conclusion.

## Concrete replay and limit

For offsets (0,6,12), use odd u, hole guards 17,19,23,29 at offsets 2,4,8,10, cutoff 31, and hidden q's 37,41,43. Exact CRT replay realizes all eight masks; the all-on case starts at u=3507413469798993430457. Trial division through 31 accepts all three named points and no intervening integer. The divisibilities by 37²,41²,43² respectively are exact. This is an artificial rough-tape example, not a search for primes or a test claiming any untouched site is prime.

The prime-to-prime relationship in Gilbreath is stronger than this adjacency: it requires the retained endpoints to be primes, and its leading wall is initialized at the actual prime 2. No amount of comparison-shape, carry-chamber, and adjacency information inside this truncated sieve sees the hidden square masks. This pinpoints a limitation of that proposed route; it neither proves Gilbreath nor makes a randomness claim about consecutive primes.
