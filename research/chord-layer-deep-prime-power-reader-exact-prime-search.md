# The exact finite square reader for deep prime-power layers

[Shannon's finite square register](./chord-layer-finite-square-register-minimum-modulus.md) proves that for fixed odd p, the optimal modulus for offsets in [0,(p^e−3)/2] is asymptotic to p^e, even though the optimal same-prime modulus is much larger. For every sufficiently large e (depending on p) there is an **exact formula** involving just two near-prime searches. In particular other composite moduli cannot become cheaper in deep layers.

For odd prime p fixed, let S_p(B) be the least number strictly greater than B of the form ℓ or 2ℓ, where ℓ is an odd prime different from p. Then for all sufficiently large e,

    M_min(p^e)
       = min( S_p(p^e−(p+3)/2),
              p·S_p(p^(e−1)−(p+1)/2) ).

The criterion comes from active finite collisions, not from the all-integer p-adic precision. The theorem does not claim that the two candidate prime searches can be selected by their asymptotic order alone.

## Normalize by the one permissible common p

Let m=p^e and J=(m−3)/2. By the cited near-m lower bound and a prime just above m, the least viable modulus M satisfies M/m→1. If p² divides M, the first positive root whose square is 0 mod M is ≤M/p <J for large e, which collides with the origin's label m. Thus M=p^α C with α in {0,1} and p∤C.

For α=0 keep all offsets. For α=1 reduction modulo p distinguishes the units from the multiples of p; all units already have label one. On the multiples of p, write j=p u. Then j² and j'² agree mod M exactly when u² agrees mod C, and the residual label is p gcd(p^(e−1),u). In either case write P=p^(e−α) and take normalized offsets

    0≤u≤J_α=(P−a)/2,   a=3 if α=0 and a=1 if α=1.

For α=1 the endpoint follows directly from floor(J/p). Since M/m→1 we have C/P→1 and J_α∼C/2. Below we exclude all nonprime shapes except twice a prime on such a long interval.

## Why the cheaper composite shapes fail

If C has an odd squared prime factor or is divisible by 16, the least square-divisible root is at most C/3, so it collides with zero. If C=4N or 8N with odd squarefree N, restrict to even u=2v. The square comparison now reads v² mod C/4. Take two positive integers v and v' near the midpoint of C/4 with v+v'=C/4, one divisible by p. Because p∤C their labels differ, and both doubled offsets fit into J_α∼C/2. Thus every surviving C is squarefree.

Suppose an odd squarefree C=AB is composite, with odd factors 3≤A≤B. Choose an odd t not divisible by p and an odd u in [1,2p−1] satisfying tB+uA≡0 mod p. The distinct offsets (tB+uA)/2 and (tB−uA)/2 collide in square mod AB, since their sum is a multiple of B and their difference a multiple of A. Exactly one is divisible by p, since p∤tB. They can be kept positive and below J_α: if A≥16p choose t=2p+1, so tB>uA and the larger offset is ≤C/4. If A<16p take t=1; B grows without bound uniformly in these bounded factors, so uA<B and the larger offset is ≤(1+o(1))B/2≤(1+o(1))C/6.

If C=2AB with odd factors 3≤A≤B, use offsets tB+uA and tB−uA instead. They have equal parity, their squared difference is divisible by 2AB, and choosing u in [1,p] to make the first offset divisible by p gives precisely one divisible offset. Take t=p+1 when A≥16p, or t=1 otherwise. The same estimates put both offsets in the normalized window for sufficiently large e. This leaves only a prime or twice an odd prime for C.

## Exact cutoff for the remaining shapes

Near the long-window optimum C>J_α. If C is an odd prime, any nontrivial collision in the window must satisfy u+u'=C. If C=2ℓ for an odd prime, equal squares imply equal parity and either u'−u or u'+u divisible by ℓ. Since these quantities have even parity, a nontrivial collision again requires u+u'=2ℓ=C: the difference is smaller than C and the sum is smaller than 2C. Conversely reflection about C/2 always gives equal square residues.

The colliding offsets are precisely an interval [C−J_α,J_α] when it is nonempty, paired by reflection. Because p∤C, they have different p labels exactly when one is divisible by p. The largest multiple of p at most J_α is (P−p)/2, since p≥a. Hence the register works exactly when

    C > J_α + (P−p)/2 = P − (p+a)/2.

A prime just above P supplies a viable candidate near P for each α, so the least candidate obtained by this cutoff is still in the long-window regime. This proves the formula in both directions. It explains, for example, the observed switches between a nearby prime, twice a nearby prime, and p times a cheaper reduced reader: for the cases 343 and 1331 the latter gives 7·46=322 and 11·118=1298. The theorem is eventual for each fixed p, and does not need these smaller observations as premises.

The [sevenfold quotient precision](./chord-circle-sevenfold-seam-exact-quotient-precision.md) uses a different finite-window ambiguity: there one must retain enough quotient digits to separate both sides of a circle. The [parity-conditioned modular budget](./gilbreath-depth118-modulus-sum-exact-fault-budgets.md) uses multiple small reads, whereas here a *single* square read must preserve a p-label. The [physical-edge audit budget](./first25-verify-physical-edge-sensors-after-noisy-frame.md) is another exact instance where restricting to actual finite offsets enlarges the available comparison strategy. This does not determine any unresolved Chan–Pak path count.
