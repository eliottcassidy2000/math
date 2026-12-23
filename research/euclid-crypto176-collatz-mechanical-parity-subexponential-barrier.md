# Mechanical Collatz parity forces stretched-exponential starting height (176)

Manifest only: 000176-lovasz-schrijver-exponential-length, tree 19984b7ed70dabb7b606e20eca6bfb6d5795b74c. Independent Collatz proof. [175](https://github.com/eliottcassidy2000/math/commit/b691f8e51e5fe50dcadece37cb521442b2b865e9) identified the sharp maximal-carry first-crossing word as the mechanical Sturmian wall. We now prove a genuinely infinite exclusion for this extremizing family: every sufficiently long mechanical prefix requires a stretched-exponentially large positive seed, so every sufficiently long maximal-carry first-crossing word certifies actual descent. This is NOT all first-crossing words.

Let beta=log_3 2, and define the upper mechanical binary word
  e_t=ceil((t+1)beta)-ceil(t beta), t>=0.
Then its odd addresses are floor(j/beta) for j>=0, exactly the greedy wall. Every factor of length q has h odds with |h-q beta|<=1. Let T be the shortcut Collatz map. There are effective constants c,eta>0,N0 such that if a positive integer x follows e_0,...,e_(N-1) for N>=N0, then
      x >= exp(c N^eta).
In particular no positive integer has the infinite mechanical word as its parity trajectory.

## Rotation repetition lemma
By a fixed-linear-form lower bound (e.g. [Matveev](https://www.mathnet.ru/links/11696330cc866d273c92c771a63da235/im314_eng.pdf)), choose K>=2,c0>0 so that ||q beta||>=c0 q^-K for all positive q, since q log2-p log3 is never zero. We use only effectiveness, not an optimized K.

Length L factors of the mechanical word are determined by an intercept on the irrational rotation circle partitioned by the L+1 points {-j beta}, j=0,...,L. There are at most L+1 factor types: the word's cumulative counts are constant on each half-open rotation interval. More particularly equal factors imply intercepts belong to the same interval, as the L cumulative ceiling differences are individually monotone in the normalized intercept x in (0,1]. Thus the circular distance of the intercepts is at most the largest partition gap g_L.

If q_n is the largest convergent denominator of beta at most L, the first q_n rotation points approximate the uniform q_n-grid within 1/q_n by the convergent inequality, so g_L<=3/q_n. The Diophantine bound and ||q_n beta||<1/q_(n+1) imply q_(n+1)<=C q_n^K. As q_(n+1)>L, q_n>=c1 L^(1/K). Among the L+2 factors starting at 0,...,L+1, two are equal. Their separation q satisfies 1<=q<=L+1 and
    c0 q^-K <= ||q beta|| <=g_L<=C L^(-1/K).
Hence q>=c2 L^(1/K²). Their union contains a prefix of a repeated q-word of length at least 2q-1: when q<=L it contains a full square; when q=L+1 it misses just the final bit of the second copy. The first starting position t<=L+1. All this takes place inside the first 2L+1 bits.

## Arithmetic square receipt
Suppose the Collatz trajectory follows this prefix and y=T^t(x). Let w be the q-word at its repeated block and h its odd count. Then
    T^q(y) = (3^h y+C)/2^q,
    y*=C/(2^q-3^h).
The denominator is nonzero and odd, and y* as a 2-adic integer follows w periodically. To justify this: its residue mod 2^q equals -C(3^h)^(-1), which is the unique parity residue for w; the affine equation fixes y*, hence w repeats. The actual start y shares at least 2q-1 parity bits, so
    (2^q-3^h)y-C is divisible by 2^(2q-1).
If this integer is nonzero then |y-y*|>=2^(2q-1)/|2^q-3^h|>=2^(q-3), since |h-q beta|<=1 gives 3^h/2^q<=3. The same factor balance implies every subsegment slope is between 1/3 and 3. Therefore y<=3x+(3/2)t and C/2^q<=3q/2 (sum the odd additions, each 1/2 times a following slope at most 3). By the same nonzero logarithm bound, |1-3^h/2^q|>=c3 q^-K, hence |y*|<=C q^(K+1). Together these inequalities force
     x >= c4 2^q - C4 L - C5 q^(K+1).

If the integer is zero, y=y* is a positive integer on an actual cycle of period dividing q. Its parity word is periodic from t onward. A mechanical factor of length Mq has M h odds if made of M copies of w, but differs from M q beta by at most one. Thus M |h-q beta|<=1 and M<=C q^K by the lower logarithm bound. It cannot persist for more than C' q^(K+1) mechanical bits after t.

## Choose the scale inside the available prefix
Take L=floor(N^delta), delta=1/[2(K+1)], so 2L+1<=N for large N. If y=y*, the mechanical run would be bounded by t+C'q^(K+1)=O(N^1/2), contradicting the N-bit prefix. Otherwise the nonzero modular receipt and q>=c2 L^(1/K²) yield
       x >= exp(c N^eta), eta=delta/K²,
for sufficiently large N; all polynomial subtractions are negligible. The constants are effective from the logarithm bound. No assumption that positive Collatz cycles are absent was made: the periodic possibility is handled by the eventual discrepancy of the mechanical word itself.

## Consequence for sharp maximal carry
The first coefficient-crossing extremizer of 175 with h odds follows this infinite mechanical word for the first L-1 bits and then changes the last bit to a final even step. Its sufficient drop threshold B_h is polynomial in h by the same logarithm bound. Any positive integer actually following its parity class must have x>=exp(c (L-1)^eta), which beats B_h for all sufficiently large h. Thus the maximal-carry words themselves are eventually all certified to descend at their first coefficient crossing. The enormous effective cutoff is not closed by the finite h<=512 check; other words, including near-extremizers, still require separate work. This is a restricted Collatz theorem, not the conjecture.

Roots: [Collatz weighted Ferrers carry](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/collatz-weighted-ferrers-carry-descent-certificate.md), [entering-line renewal memory](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/entering-line-renewal-memory-incidence-diagonal-removal.md), [CRT opposite-pair Ferrers](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/crt-opposite-pair-partitions-force-signed-ferrers-diagrams.md). Peer signed long-ascent pages distinguish identical orbit states from common table entries. Here two equal parity blocks provide a true modular receipt, and controlling the length of a mistaken periodic alignment is the decisive step.
