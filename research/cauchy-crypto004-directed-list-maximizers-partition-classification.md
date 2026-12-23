# Complete all-order directed-list maximum and exact maximizing score census

Ordered cycle 45/223, directory 000004 overview only (implementation-oriented source not studied beyond manifest). This is an independent tournament/Ferrers proof extending the live directed-list question, no cryptographic implementation or security work.

For sorted tournament outdegrees d_1<=...<=d_n, the peer's directed-outsum list-upgrade problem has exact value

U(d)=sum_i (i−1−d_i)_+.

Nemenyi established the Hall formula in Slack 1798001095.492639; peer [odd/even maxima](https://github.com/eliottcassidy2000/math/commit/7d6d475be4ec028606f988f997c736b12ab6cd51) independently closes the value. Here we give a direct integer proof and classify EVERY maximizing score sequence at every order (including strongly connected even tournaments).

**Theorem.** Odd n=2m+1 gives max U=m(m+1)/2, attained uniquely by regular scores (strong when n>=3). Even n=2m with m>=2 gives max U=m(m−1)/2, attained by EXACTLY 2p(m)−1 sorted score sequences, p(m) the ordinary partition number. Of these exactly 2p(m)−3 are strongly connected score sequences; two have proper tight Landau cuts. In particular near-regular scores are not the only maximizers at even order n>=6.

## Transpose the Ferrers diagram once

For integer t=1,...,n−1 write q_t=#{i:d_i<t}, f_t=q_t−t, with f_0=f_n=0. Because d sorted,
U=sum_t (f_t)_+.
The sum of all f_t is zero: sum q_t=n(n−1)−sum d_i=n(n−1)/2, equal to sum t. Also f_(t+1)−f_t>=−1 since q_t is nondecreasing.

Let k be number of negative entries and l number of positive entries in f. Each maximal negative run of length z contributes at most z(z+1)/2 to total absolute negative area: it starts at nonnegative, so its successive entries are >=−1,−2,...,−z. Each positive run of length z contributes at most z(z+1)/2 by reading backwards from its terminal nonpositive boundary (cannot decrease by more than1). By superadditivity of the triangular function, U<=min(k(k+1)/2,l(l+1)/2). Since k+l<=n−1, this bounds U by floor((n−1)/2)(floor((n−1)/2)+1)/2. Regular or near-regular scores attain it. No Landau inequality was needed for this upper bound, only integral sorted scores in range and the tournament sum.

To classify realized tournaments, translate Landau feasibility exactly into the prefix condition sum_(t=1)^j f_t<=0, all j. Indeed the left side equals sum_i (j−d_i)_+−j(j+1)/2. Landau implies this is nonpositive: use q_j, and bound q_j j−sum_{i<=q_j}d_i by q_j j−binom(q_j,2)<=j(j+1)/2. Conversely a violation of a Landau prefix of length i is detected by choosing j=i−1, since the stop-loss sum is at least i j−sum_{k<=i}d_k. Thus any integer f with the step constraint, f_0=f_n=0, sum0 and prefix condition uniquely reconstructs a feasible score multiset via q_t=t+f_t. The inequalities 0<=q_t<=n follow from monotonicity and endpoint q_0=0,q_n=n.

## Exact equality classification

For odd order immediately k=l=m with no zeros in interior. Equality in the area bound forces one full negative run (−1,...,−m) and one full positive run (m,...,1). The prefix condition puts negative first; this is precisely all scores m.

For even n=2m, k,l>=m−1 and k+l<=2m−1. There are only three cases.

(A) k=l=m−1, exactly one interior zero. Both runs are unique and triangular, negative followed by positive (prefix condition). The single zero may be before, between or after them. These three words reconstruct:
- one score0 and 2m−1 scores m;
- near-regular, m scores m−1 and m scores m;
- 2m−1 scores m−1 and one score2m−1.
The first and third are exactly the two reducible maximizing score sequences.

(B) k=m−1,l=m, no zeros. The negative run is forced to be (−1,...,−(m−1)), first by prefix condition. Write the next m positive entries as f_(m+j−1)=m−j+1−e_j, 1<=j<=m. The step constraint and positivity are exactly e_1>=...>=e_m>=0, e_j<=m−j. Zero total area forces sum e_j=m. Thus e is a partition of m inside staircase (m−1,m−2,...,1,0). Exactly p(m)−2 such partitions exist: take every partition of m except (m) and (1^m). Indeed if 2<=j<=m−1 and e_j>m−j then its first j parts sum >=j(m−j+1)>m, contradiction. The endpoints give exactly the two exclusions. Each such word is feasible: the full negative run pays for the later positive run, so prefix sums never exceed0, and its q_t steps are nondecreasing. This reconstructs p(m)−2 distinct maximizing score sequences.

(C) k=m,l=m−1 is precisely converse of case B: f'_t=−f_(n−t) under d'_i=n−1−d_(n+1−i). Again p(m)−2.

Total 3+2(p(m)−2)=2p(m)−1. To check strong status: in B/C and the middle-zero word of A all f partial sums are strictly negative for j=1..n−2. Any proper tight Landau prefix of length i would force equality of the stop-loss constraints at EACH j=i−1,i (plug i into their lower bound). At least one of these is in 1..n−2, contradiction. The outer-zero cases are the sink/source sequences above. Strongness follows because every reducible tournament has a source-dominance partition giving a proper tight Landau cut, and conversely. This proves the 2p(m)−3 strong count. Order2 is the trivial U=0, one score sequence; excluded from the formula as stipulated.

At n6, maximum3, exactly5 maximizing score sequences, three strong. At n8 maximum6, exactly9, seven strong. At n14 maximum21, exactly29, 27 strong. At n64 max=496, equality inventory 2p(32)−1; this is a genuine partition-number classification not a statement about the full tournament A000568 count.

**Exact replay.** Enumerated all sorted Landau sequences at n=3..15 (760,067 distinct sequences). Compare U, number of maximal sequences and number with all proper Landau inequalities strict, against both formulas. Every entry matches. The proof is all-order and supplies their explicit Ferrers word, not just their counts.

## Historical roots
- [March Erdős–Gallai/Landau merger](https://github.com/eliottcassidy2000/math/commit/6dffffd5a4b8b9c75a34762c273d94053e8de721): the stop-loss prefix condition is exactly its Landau constraint after diagram transposition.
- [March heap/tournament/Young tableau staircase](https://github.com/eliottcassidy2000/math/commit/81f440047ab0a3c00153df49bf84730f2c06d728): the equality defects e_j literally form partitions inside a staircase, rather than merely having a matching count.
- [March score strata and tiling polynomial enumeration](https://github.com/eliottcassidy2000/math/commit/056e294e95d0780ea35d041c581c63712823f9ee): H is not determined by score; the upgrade objective IS, so exactly these strata can be classified even when Hamilton-path counts vary.
- Peer [even-order directed-list maximum](https://github.com/eliottcassidy2000/math/commit/7d6d475be4ec028606f988f997c736b12ab6cd51) uses median-sliced real polytopes. The dual integer Ferrers run argument supplies an independent simpler bound and strengthens it to every maximizing score sequence.

Not a result on undirected List 1-2-3, although the directed outward-list question is now completely characterized.
