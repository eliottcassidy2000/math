# 013: Signed equivariant random mapping has an exact two-rail orbit law

Scope: [000013-pq-vrf](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000013-pq-vrf) is specialized cryptographic engineering; metadata only. This independent problem uses a uniform random functional graph with an involution. It is a random dynamical control, not a verifiable random function design or claim about actual computational randomness.

Let f be a uniform random map on N labels. Independently choose a fair sign sigma_i for each label. Lift to 2N signed labels by F(i,e)=(f(i),e sigma_i), e=+/-1. This is precisely a uniform random map commuting with free sign reversal; choice of quotient target and lift sign is independent at each label.

From a fixed start, let A be the quotient tail length before entering its eventual cycle, B the quotient cycle length, L=A+B the number of distinct quotient sites visited. For a>=0,b>=1,a+b<=N, the exact joint law is
Pr(A=a,B=b)=(N-1)_(a+b-1)/N^(a+b).
The first a+b-1 transitions must visit a new label, then the next transition must hit exactly the named earlier label at index a. Thus conditional on L=l, A is uniform on 0,...,l-1 and B=l-A.

On the quotient cycle the product of its independent signs is another fair sign, independent of A,B. If positive, the cover splits into two signed cycles of length B; if negative, it forms one cycle of length 2B. The signed orbit tail length remains exactly A in both cases: quotient transient labels never recur, and all lift labels on the quotient cycle are already periodic. This gives the full joint signed orbit law by a single independent fair doubling of B. It is the named holonomy bit, not the total number of sites, that selects whether the two rails meet.

## Limit and exact cycle inventory

The usual birthday product gives Pr(L>l)=prod_{j=1}^l(1-j/N) for l<N. Hence L/sqrt(N) tends to a Rayleigh variable R with survival exp(-t²/2). Conditional uniformity of A gives (A/L,B/L)->(U,1-U) with U independent uniform on [0,1]. The signed period /sqrt(N) therefore tends to R(1-U)(1+J), where J is an independent fair {0,1} bit. The total distinct signed orbit count /sqrt(N) tends to R[1+J(1-U)]. The means converge by the birthday-product tail bound; their limits are respectively (3/4)sqrt(pi/2) and (5/4)sqrt(pi/2), compared with quotient means B/sqrt(N) -> (1/2)sqrt(pi/2) and L/sqrt(N) ->sqrt(pi/2).

The expected number of quotient cycles of length l is (N)_l/(lN^l), by counting oriented l-cycles and multiplying the probability that each prescribed quotient transition occurs. Consequently the expected number of signed cycles of length l is
(N)_l/(lN^l) + 1[l even]*(N)_(l/2)/(l N^(l/2)),
taking impossible lengths as zero. The first term is the two untwisted lifts times probability1/2; the second is the single twisted lift from length l/2 times probability1/2. At a specific quotient cycle the two alternatives have the same total periodic sites, despite different symmetry structure.

Three archive roots: [paired trajectory rotation fence](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/collatz-paired-trajectory-all-band-rotation-fence-and-skew-budget.md), [binomial Frobenius shortest cycle and mark loss](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/binomial-frobenius-shortest-cycle-and-mark-loss.md), [Abelian character path gluing](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/abelian-frobenius-character-path-gluing.md). This is a precise fair random two-rail model whose quotient can discard a cycle-doubling register. It gives no justification for treating Collatz or tournament automorphism towers as independent random maps.
