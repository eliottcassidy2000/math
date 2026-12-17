# The prime-2 parity fence reaches millions of depths

Use the [unconditional 2048-column parity anchor](https://github.com/eliottcassidy2000/math/blob/401ea0161e313fb06e56e8e5883113570c5208dd/research/gilbreath-prime2-every-later-edge-2048-parity-budget.md), certified from actual prime half-gaps through 149,757,877. With the same n≥8,431,616 and P=2048 as there, let c_j(n) be the right-edge entries of the half-gap triangle at any later actual endpoint. For **every** integer T≥0, at least

    max(0, P−ceil(T/P))

different classes modulo P contain an odd c_j(n) at some depth j≥T. In particular there are at least that many odd entries in the tail. The estimate costs one rank dimension per **block of 2048 depths**, not per single depth.

For the [exact reverse-fold dominance test](https://github.com/eliottcassidy2000/math/blob/eedfb1f5a9f3944d1b895cb2cea24b24f0346d8a/research/gilbreath-leading-one-exact-gap-hole-criterion.md), a driver at depth j cannot dominate if

    c_j(n) ≤ 1 + max(0,2048−ceil((j+1)/2048)).

For example, every driver up to depth 1,048,575 of height at most 1537 is safe, and every driver up to depth 2,097,151 of height at most 1025 is safe. These are unconditional all-later-endpoint statements; they do not assume a recurrence bound on actual gap sizes. They do not exclude hotter or deeper drivers, or raise the existing lower bound 2049 on the total gap ceiling.

## Keep the anchored matrix, project out the shallow depths

Write b_i=g_i mod 2 for the half-gap parity. Fix the future endpoint n and choose s in [0,P−1] such that s≡n−(P−1) mod P. Form the anchor matrix

    M[q,u]=b_(s+Pq+u),    0≤q<H, 0≤u<P,

where H=4116 in the pinned certificate. The full two-block anchor rank proves that M has rank P for **each** possible s. Just as in the anchor proof, write n−s−Pq−u=P h(q)+(P−1−u): there is no low-digit borrow. Inverse Pascal and Lucas give, over F₂,

    M[q,u] = Σ_(j with c_j(n) odd) binom(h(q),floor(j/P)) binom(P−1−u,j mod P).

There are two ways to group this sum, and both matter. First, all terms with j<T have their column vectors in the span of

    q ↦ binom(h(q),k),   0≤k<ceil(T/P).

This loses at most ceil(T/P) rank, regardless of the number of shallow odd entries. Second, in the remaining sum, all terms with the same j modulo P share the same row vector u↦binom(P−1−u,j mod P). So the rank of the deep sum is at most the number of **distinct deep odd residue classes**. By subadditivity the latter number plus ceil(T/P) is at least rank(M)=P. This argument applies for arbitrary T, even beyond the available depths when the stated bound is zero.

Equivalently the 2048 low address directions of the same anchored matrix must still be paid for once the shallow high-digit directions are factored out. This is not a second parity census and uses no primes at a larger height than the original certificate.

## Discriminating endpoints

For a possible lower-gate failure at depth j, the driver must now have height at least

    2 + max(0,2048−ceil((j+1)/2048)).

So a proof of a separate height-versus-depth envelope only has to beat this staircase, not certify every binary comparison explicitly. Conversely, deep binary charge does not by itself bound one large driver or the true next gap. The [unrooted two-wall result](https://github.com/eliottcassidy2000/abstract-structures/blob/758a9bef93719788ac593cd2fad53e53fe220a3a/research/gilbreath-consecutive-prime-cluster-two-affine-walls-proof.md) explains why keeping this anchored matrix is essential rather than trying to impose a universal contraction on translated blocks.
