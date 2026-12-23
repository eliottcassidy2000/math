# Ternary affine trees: exact binary leaf-distance staircase

Source motivation: [000089](https://github.com/eliottcassidy2000/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000089-unconditional-pke-constant-depth). Independent finite combinatorial theorem, not a cryptographic implementation.

Let a rooted full ternary tree have depth h. At each internal node its value is P(0) for an affine polynomial over a field of size at least four; its three children have values P(t_i) for distinct nonzero t_i. A fixed bank of leaves is read. Its distance D is the minimum Hamming difference on those leaves between assignments with distinct roots. For a leaf D is one if read, zero otherwise. If child distances are a≤b≤c, then D=a+b. Indeed a difference assignment with nonzero parent can have at most one zero child; it can make any prescribed child zero and both others nonzero. Scaling makes the optimal descendant difference attainable at every prescribed nonzero child value.

**Theorem.** The smallest leaf bank with distance at least D, 0≤D≤2^h, is
F_h(D)=sum_{0≤i<D} 2^(h-popcount(i)).
Thus F_h(2^j)=2^(h-j)3^j. In particular the one-error budget is 2^(h+1) for h≥2; one flagged erasure costs 3·2^(h-1) for h≥1; both cost 9·2^(h-2) for h≥2. In general require D≥2f+e+1 for f errors and e erasures: two possible roots have disjoint corrupted-read sets exactly under this condition.

Proof of optimality. Define f_0(0)=0, f_0(1)=1. For M=2^(h-1), C=f_(h-1)(M), let f_h(x)=2f_(h-1)(x) up to M and 2C+f_(h-1)(x-M) thereafter. These are exactly the binary digit sums in the theorem. For 0≤a≤b≤L=2^h we prove simultaneously
(I) f_h(a)+2f_h(b)≥2f_h(a+b) when a+b≤L;
(II) f_h(a)+2f_h(b)≥2f_h(L)+f_h(a+b-L) otherwise.
The base is immediate. Write f=f_(h-1). For I, when a,b are in the lower block, use preceding I if their sum≤M and preceding II if ≥M, scaling by two. If b=M+b', reduce to f(a)+f(b')≥f(a+b'), a consequence of preceding I by sorting and monotonicity. For II, if both a,b≥M subtract M and use preceding I or II according as their remainders sum ≤M or ≥M. If a≤M≤b, put b=M+b'; now a+b'≥M and the required inequality is f(a)+f(b')≥C+f(a+b'-M). This follows from preceding II after sorting and f(max(a,b'))≤C. This completes induction.

Every bank whose child distances are a≤b≤c has cost ≥f(a)+2f(b)≥f_h(a+b); since a+b≥D this is ≥f_h(D). Attain equality at child distances (0,D,D) for D≤M, and (D−M,M,M) for D≥M. Inductively construct those banks. The staircase begins at depth 3 with 0,8,12,16,18,22,24,26,27.

Connections to archived work (distinct roots):
- [apex-moment-pell-erasure-rails.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/apex-moment-pell-erasure-rails.md)
- [affine-peeling-parity-tree-depth.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/affine-peeling-parity-tree-depth.md)
- [cap14-first-hot-ternary-exact-binary-read.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cap14-first-hot-ternary-exact-binary-read.md)
The Pell erasure rails price missing labels in a rigid moment chart, whereas here distance prices all root-distinguishing transcripts. Affine peeling asks when a partition can be realized by nested questions; here the nested tree is fixed and the leaf bank is optimized. The cap14 exact binary chart transports a ternary mode as Rule90; here a ternary tree has a binary digit-weight recursion even without a cellular automaton. These are explicit parallels, not implications about primes. The peers' marked arity/threshold budget theme now has an exact depth-uniform distance frontier.
