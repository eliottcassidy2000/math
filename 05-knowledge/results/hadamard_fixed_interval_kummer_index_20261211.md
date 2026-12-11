# Fixed coefficient interval banks read the multiplicative index of 2

Continuation of [the interval gain-graph threshold](https://github.com/eliottcassidy2000/math/blob/393324ab580a8cbfe0912aac07974d12f8e8b93b/05-knowledge/results/gauss_interval_primitive_reads_gain_graph_exact_odd_obstructions_20261211.md). The coefficient choices below are rational constants fixed before the characteristic is known. The varying information is the Frobenius of the prime, not the choice of stencil.

## One stencil

Fix k≥2. Read every interval of k distinct factors U_i (including every singleton), with coefficient 2^(1−(j−i)) on the interval (i,j]. For example the six reads on U,V,W are U,V,W, UV/2, VW/2, UVW/4. At a prime p>k and a prime ℓ|p−1, put a=log_g(2) mod ℓ in a primitive generator frame. If z_i is the local log label of factor i, an interval is allowed exactly when

    z_(i+1)+...+z_j + (1−(j−i))a ≠ 0 mod ℓ.

If a≠0, take each z_i=a: every read has the one nonzero log a. If a=0 and ℓ>k, take each z_i=1. If a=0 and ℓ≤k, the k+1 prefix potentials would have to be distinct in F_ℓ, which is impossible. Thus the exact obstruction set is

    {ℓ prime: ℓ≤k and ℓ | [(p−1)/ord_p(2)]}.

Indeed the index equals gcd(p−1,log_g(2)). This includes the binary sign gate: on p≡3,5 mod 8, 2 is a nonsquare, and all singleton and interval reads can take the required nonsquare sign at once; on the other two odd classes the length-two read must be square if both inputs are nonsquare. The test is independent of the generator choice.

With the translation convention that gives each edge equality the gain g_ij=(1−(j−i))a, its signed triangle sum g_ij+g_jh−g_ih equals a on EVERY increasing triangle. Changing a prefix potential gauge only adds a coboundary, so this constancy is intrinsic. The paired relation up to re-gauging becomes “all colors distinct” precisely at vanishing Kummer label. This is a converse to the moving-coefficient trick: the graph and all coefficients stay put while the prime changes the holonomy. Zsigmondy sees *first appearances* in the order clock; the clique sees missing prime factors of the *index* of that same clock.

## Exact law in a fixed cutoff

Let L be the odd primes ≤k. Conditional on p≡5 mod 8, the obstruction indicators indexed by L converge jointly to independent Bernoulli variables of parameters 1/(ℓ(ℓ−1)). If one conditions additionally on p≡1 mod product(L), the parameters instead are 1/ℓ, still independent. In particular every palette occurs with positive density even in the latter progression, where no gate may be dismissed as inactive.

Proof: for any subset take D to be its product. Simultaneously failing those gates is equivalent, outside finitely many primes, to completely splitting in Q(ζ_D, 2^(1/D)). For p≡1 mod D all D roots of unity are available, and the power test at each ℓ|D is exactly the D-th-power test in the cyclic multiplicative group. Over Q(ζ_8D), a prime at 2 has normalized v(2)=4, since Q(ζ_D) is unramified at 2. For α=2^(1/D), the extended valuation v(α)=4/D has denominator D because D is odd. So the local ramification index is at least D, and the extension by α has degree exactly D. Consequently adjoining ζ_8 to the splitting field does not shrink its four cyclotomic choices: the degree of the combined Galois extension is 4Dφ(D), and that of the original splitting field is Dφ(D) (same valuation proof with v(2)=1). Chebotarev gives joint conditional probability 1/(Dφ(D)) in the class 5 mod 8. For the all-active progression use Q(ζ_8M), M=product(L), and the same valuation argument for every D|M; exactly one in D Frobenius lifts in the specified base fibre fixes α. Joint inclusion probabilities factor, hence independence. The arithmetic input is ordinary finite Chebotarev/Kummer theory, as in [Järviniemi–Perucca–Sgobba, Unified treatment of Artin-type problems II](https://orbilu.uni.lu/bitstream/10993/52916/1/JPS.pdf).

For fixed k one can pair this local statement with the linked moving-input theorem on the translates U_i=x+i, as in the original interval note: the binary constraint is already accounted for; at all odd gates the assignments above certify consistency whenever allowed. Thus the positive-density assertion concerns a fixed interval coefficient bank and, subject to that theorem's carrier hypotheses, it is not a choice of a separate bank at each prime. The purely local obstruction calculation needs no carrier assumption.

Taking k→∞ after taking the prime density yields the Artin product including the 1/2 binary factor. Interchanging those limits requires controlling index divisors that grow with p; the finite graph law supplies no such tail estimate. This gives a fixed graph model of the finite Artin sieve, not a proof of Artin.

Replay: see companion JS; direct checks cover 51 local cases and the first 4,510 admissible residue-class primes above 7 through 200,000. The smallest all-active example seen at each mask is not part of the theorem. There is no requirement that the rare triple-obstruction mask already appears in that window.
