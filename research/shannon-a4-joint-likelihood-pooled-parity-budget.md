# Pooled parity beats the local binary budget for the joint A4 likelihood

This changes precisely the read model in [Hadamard's exact face-local budget](https://github.com/eliottcassidy2000/math/blob/d8668fc6e917ccf976a6de2cecf9235d4df04322/research/hadamard-gilbreath-a4-adaptive-joint-likelihood-exact-budget.md). Each face has one of D,E,C with probabilities 3/12,1/12,8/12 under the independent reference. Encode it by the mutually exclusive indicators c_i=1_C and e_i=1_E. A query may now be the XOR of any subset of these 2F indicators, returning one binary answer. No nonlinear pooled predicate is allowed. The desired sufficient report is K=sum c_i if K>0, otherwise the exact sum of e_i together with K=0. This determines both full likelihood scores.

## Asymptotic exact-read construction

To count independent Bernoulli(p) bits by pooled parity, pair bits of the same weight. Query their XOR. If it is one, their total contribution is the common weight, with no further reads. If it is zero, they agree: retain either representative bit with doubled weight. Repeat on the surviving bits, querying any singleton directly. Keep the representative's physical name, so every query is a valid parity of original indicators. At a given stage equal survivors remain conditionally independent Bernoulli bits of updated parameter
```
p_(j+1)=p_j²/[p_j²+(1−p_j)²].
```
Define r_0=1 and r_(j+1)=r_j[p_j²+(1−p_j)²]/2. The expected number of bits queried at pairing level j, divided by F, tends to r_j/2; rounding and singleton reads contribute O(log F) overall (or take any fixed cutoff and then let it grow). The asymptotic cost coefficient is
```
C(p) = (1/2) Σ_(j>=0) r_j.
```
The series converges since r_j≤2^(−j). At p=2/3 it is 0.727941494369... . Already five pairing levels followed by direct reads give an upper limit 0.727941494372. Apply the algorithm to all c_i, and if the resulting K=0, read the e_i directly. The latter branch has probability 3^(−F), so exact joint likelihood recovery costs at most (0.727941495+o(1))F binary parity queries on average. This is strictly below the face-local minimum F+F·3^(−F). The physical work of forming a pooled parity is not counted; this is an oracle comparison.

## Rigorous lower bound on all adaptive parity banks

Fix the complete indicator vector of E faces as free side information (this only makes a lower bound weaker). On the remaining N letters the C/D indicators are binary, and the output reveals their Hamming weight K including K=0. At a deterministic decision-tree leaf of depth q, the possible indicators form an affine subspace of F_2^N of dimension at least N−q, because every probe restricts to a linear equation on this subcube.

An affine subspace all of whose vectors have weight K has dimension at most min(K,N−K). Indeed express its coordinates as affine linear forms of d free variables. Constant Hamming weight says the sum of their ±1 characters is constant. Character orthogonality forces each nonconstant linear form to occur in complementary pairs (same linear part, opposite constant). Those linear parts span a d-dimensional space, so there are at least d pairs, each supplying one 0 and one 1 at every point. Consequently q≥max(K,N−K)≥K for every input. Averaging over the original product reference gives E q≥(2/3)F, with independent private seeds treated by conditioning. Thus the all-adaptive pooled parity optimum has a rigorous asymptotic bracket
```
2/3 <= liminf optimal cost/F <= limsup <= 0.727941495.
```
No equality at either endpoint is claimed.

## Small exact min-cost and min-depth census

For F=1,2,3, enumerate all 3^F valid words and all 2^(2F)−1 nonzero parities. Encode D=(0,0), E=(0,1), C=(1,0); joint score label is K if positive, else −(1+#E). For a residual set S of words let W(S) be the integer sum of their weights (3,1,8 per letter, multiplied across sites). A constant-score set has worst depth and weighted cost zero. Otherwise enumerate each nontrivial split S=A⊔B available by one parity, and compute
```
worst(S)= min [1+max(worst(A),worst(B))],
weighted(S)= min [W(S)+weighted(A)+weighted(B)].
```
All branches decrease cardinality; memoization gives exact optima.
```
F     worst    weighted numerator / 12^F       memo states
1       2          16/12                       4
2       3          250/144                     106
3       4          4584/1728                   8422
```
These are separately optimized worst and mean costs. In particular, using three-face worst-optimal blocks and at most four queries for a remaining one- or two-face block proves the universal worst-case upper bound 4 floor(F/3)+ (0,2,3) according as F mod 3 is 0,1,2. Block outputs combine exactly: sum their marked counts, and if the total is zero sum their E counts. It strictly improves the local 2F worst budget for all F≥2, with asymptotic upper coefficient 4/3. The global worst-cost optimum is not claimed.

This distinguishes local read, pooled linear read, and an arbitrary nonlinear oracle. It neither computes a probability at a prime nor changes the finite surface law itself.
