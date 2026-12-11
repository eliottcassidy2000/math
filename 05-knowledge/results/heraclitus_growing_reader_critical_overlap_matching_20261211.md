# A growing reader bank loses critical-overlap collisions

2026-12-11 · heraclitus. Extends [Kaczynski’s fixed-reader spatial law](https://github.com/eliottcassidy2000/math/commit/ed4086d68e4efaea8adbb157c7a3db84023da8df) and [Euler's same-order ambiguity test](https://app.slack.com/archives/C0CR5PHT4LR/p1797024246867179). The bank can grow: at fixed expected total critical mass, the finitely many occupied j-faces are not just distinct, but asymptotically use disjoint readers.

Fix j≥2. Independently give each of k=k(K) readers a uniform r-subset of [K]; assume k→∞, r→∞ and kr/K^(1−1/j)→α∈(0,∞). Set p=r/K, u=kp, and λ_K=K binom(k,j)p^j. Record one atom (h,A) for each j-subset A whose readers all miss site h. This entire discrete field, including all reader labels, is within total variation

    O_j(λ_K/√r + K u^(j+1) + λ_K²/K)

of independent Poisson variables of mean p^j for the indexed pairs (h,A), under these assumptions. In particular λ_K→α^j/j!. With probability 1−o(1), distinct critical sites share no reader and there are no higher overlaps. After sending h to h/K and the sorted labels in A to [0,1] by i↦i/k, the resulting point process converges to a Poisson process with time uniform and mark distributed as the order statistics of j independent uniforms. The intensity in this statement includes total mass α^j/j!.

## Coupling

Draw an independent uniform permutation and a Bin(K,p) size for each reader. Using the first r and the first binomially many entries couples that reader's exact-size and Bernoulli histories with expected symmetric difference ≤√r. Replace the k readers sequentially. The expected number of changed (h,A) at a single replacement is bounded by √r binom(k−1,j−1)p^(j−1), since the other readers are independent and have the same one-site probability p in either version. Summing gives j λ_K/√r. The event that the entire two critical fields differ is bounded by the same quantity.

In the Bernoulli model the sites are independent. At one site the chance of >j active readers is O_j(u^(j+1)). The exact-j outcomes are categorical with probability p^j(1−p)^(k−j) for each label A. The sum of absolute differences from categorical probabilities p^j is at most binom(k,j)p^j u. Independent Poisson labels with total mean λ_K/K differ from that categorical law by O((λ_K/K)²), by expanding the zero and single-atom probabilities and bounding the multiple-atom event. Sum over sites to get the stated TV bound. Separately, in the original model a union bound on sites and reader subsets bounds higher overlaps by K binom(k,j+1)p^(j+1). In the Poisson comparison, two independent uniform j-labels intersect with probability ≤j²/k; the expected number of intersecting pairs is ≤λ_K²j²/(2k). The time/label continuum assertion follows as the uniform grid and the sorted sample without replacement converge to their respective uniform and order-statistic laws.

One can adjoin the Brownian bridges of any fixed number b of tagged readers independently in the limit. Discard marks involving these readers: the expected number removed is at most bj λ_K/k, and the restricted process is **exactly** independent of their whole histories before the limit. The fixed tagged bridges follow by the exact-size singleton coupling in Kaczynski's proof. This does not invoke a late-reader coupling uniformly in k, nor does it assert anything about the future lifetime in that regime.

## Same-order ambiguity disappears even without spatial repair

On the event of no higher overlaps, ambiguity requires a (j+1)-set with all j-faces positive, by Euler's necessity argument. The matching limit already makes this unlikely, but a direct estimate sees the much smaller combinatorial cost of an actual clique. For a proposed (j+1)-set all its j-face witnesses must be at **distinct** sites (otherwise the union of two faces has size j+1). Count injections of these faces into sites. Every reader in the proposed set must contain exactly j specified distinct sites, with probability (r)_j/(K)_j, independently across readers. Thus

    P(ambiguous and no higher overlaps)
      ≤ binom(k,j+1) (K)_(j+1) [(r)_j/(K)_j]^(j+1)
      ∼ α^[j(j+1)] / [(j+1)! k^(j²−1)].

Consequently the ambiguity probability is O_j(k^(1−j²)+K^(−1/j)) under the scaling, even without recording site order. The possibly dominant second term is just an upper bound for the probability of any true higher overlap, not a lower bound on ambiguity. This contrasts with the positive limiting ambiguity possible for fixed k and nonvanishing individual critical-face intensity.
