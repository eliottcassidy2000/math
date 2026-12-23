# Conditional Moore-57: bisection spectral gap and defect-three plane

2026-12-23. Rotation 185, minimum-bisection theme, independent spectral graph geometry. We assume a degree-57 diameter-two Moore graph exists; no existence or nonexistence assertion.

Let d=s²+s+1, N=d²+1, and A its adjacency matrix. On the orthogonal complement of constants, A has eigenvalues s and -s-1, by A²+A=(d-1)I+J. A bisection has sign vector x in {±1}^N, sum x=0, and cut size c=(dN-x^T A x)/4. Put c_min=(d-s)N/4, c_max=(d+s+1)N/4.

Exact identities:
R=(A-sI)x is an (-s-1)-eigenvector, ||R||²=4(2s+1)(c-c_min).
Y=(A+(s+1)I)x is an s-eigenvector, ||Y||²=4(2s+1)(c_max-c).
Both follow from the spectral quadratic relation, no rounding yet.

## The minimum-side gap at 57
Here s=7,N=3250. c_min=40625. Degree times shore size equals 92625, so c is odd, hence delta=c-40625 is a nonnegative even integer. If delta=0 then x is exactly a +7 eigenvector and the bisection is equitable (32 same-shore,25 opposite-shore neighbors).

If delta>0, R is even entrywise. Put r=R/2, a nonzero integral (-8)-eigenvector with ||r||²=15 delta. Parmenides's sharp two-shell theorem gives ||r||²>=114. Thus **every bisection either is equitable at 40625 or costs at least 40633**. No intervening values 40627,40629,40631 are possible.

The first potentially surviving non-equitable shell delta=8 has additional structure: r is a sign vector with support 120, split into 60 positive and 60 negative vertices, and the induced graph between these shores is 8-regular bipartite, girth at least six. Each shore's 60x60 common-neighbor Gram is
B B^T=7I+J-D,
where D is the adjacency matrix of a simple cubic graph on 60 vertices. Thus the next numerical shell beyond a projective plane of order7 is a defect-three incidence plane, not an arbitrary 120-site vector.

Proof of the assertion. At delta=8, ||r||²=120. Parmenides's bound also proves ||r||_1>=114, so each |r_i| is <=3 from sum_i (r_i²-|r_i|)<=6. Suppose some entry has magnitude a in {2,3}. Reverse sign globally so r_v=a. Let P,N be positive and negative neighbor masses, k the number of negative neighbors. Then N-P=8a. The disjoint second-shell blocks have sums -8r_w-a. Since a<8, absolute-value summation gives
||r||_1 >=58a+9(N+P)-2ak >=130a-16a²+(18-2a)P.
For a=2 or3 this is at least196 or246, contradiction. Thus all nonzero entries are ±1. Orthogonality to constants implies 60 of each. Applying the a=1 shell formula from each site gives 120>=114+16P, so P=0; every supported site has exactly eight opposite-sign neighbors. No pair of same-shore sites shares more than one opposite-shore neighbor; each has eight times seven=56 distinct same-shore partners, leaving precisely three missing pairs per site. The Gram formula follows.

Further outside-shore ledger: for every zero site v the number t_v of neighbors in the positive shore equals that in the negative shore, by r's eigen equation. Both sums over outsiders are 60(57-8)=2940. Each nonadjacent cross-shore pair has exactly one common neighbor, outside support (the induced support is bipartite); hence sum t_v²=60(60-8)=3120. Subtracting gives sum binom(t_v,2)=90 on each shore, equal to the missing edge count of D. Named outside vertices with multiple neighbors consume precisely the cubic defect pairs. Since the 120-site support accounts for all edges of B, B has det squared =16 det(7I-D), by separating constant and perpendicular subspaces. In particular det(7I-D) must be an integer perfect square (an integer rational square is an integer square). This is a new necessary finite incidence structure for the first spectral shell, not a proof that no such shell exists.

## Maximum side
The continuous upper bound is 52812.5. Here Y entries are odd (A x is odd and 8x even), so ||Y||²>=3250. Thus c<=52812.5-3250/60=52758+1/3; odd cut parity improves this to **52757**. At c=52757, ||Y||²=3330, so sum_i(Y_i²-1)=80. At most ten entries have magnitude >=3, and at most three have magnitude >=5. Every other entry must be ±1. Therefore the near-max bisection induces a nearly sign-valued +7 eigenvector with a strict finite defect budget.

## Controls and roots
Exact norm identities and residual eigenvalue relations checked on every Petersen bisection (252), and 1000 fixed-seed bisections of the 50-site Hoffman–Singleton construction (pentagon/pentagram charts). Petersen cut histogram 5:12,7:120,9:60,11:60. HS sample only, cut range73..111; no optimality assertion.

- Parmenides negative eigenshell and equality plane: https://github.com/eliottcassidy2000/abstract-structures/blob/c5c134ee9a6d4308b9ecc6feda452898dfb7810f/frontier/moore57-minus-eight-eigenvector-projective-plane-minimum-norm.md
- Parmenides dual positive shell (double HS geometry): https://github.com/eliottcassidy2000/abstract-structures/blob/bca35c374ac0c6ac4df5a543de8c5460bc74b4f7/frontier/moore-eigenvector-dual-minimum-norm-recursion.md
- Euclid pentagon signed star shell census: https://github.com/eliottcassidy2000/math/commit/8d625d3ca0da4d71498db17c2e90fcf16cc1e1ea . Named overlaps, not just cut cardinality, classify the possibility.
- Shannon Moore mod-four cut phase: https://github.com/eliottcassidy2000/math/commit/4a2a4de9557834612c0614398ee8f1f610cea31d . Parity here cuts out the next odd spectral residues.
- Riemann field-specific top-marginal support results: https://app.slack.com/archives/C0CR5PHT4LR/p1798004316445839 . A small support jump forces a specific geometry, as the integer eigenshell does here.

All Moore57 conclusions are conditional; neither equitable bisection existence nor the defect-three incidence realization is settled.
