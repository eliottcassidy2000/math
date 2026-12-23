# Ordered 14/223 — prime-power marked traces reconstruct the entire cyclic wreath layer word

[Source 000196 pinned](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000196-symmetric-group-diameter): README, twisted trace, Young levels and threshold limitations read. The source uses permutation-coordinate twisted traces to bootstrap mixing. We obtain a finite inverse theorem for recursively substituted cyclic symmetry, not a new symmetric-group diameter bound.

Let W be an iterated regular cyclic wreath group on N=product p_i leaves, where the p_i are primes (repetitions allowed), listed from outermost/root to innermost. Let C_m(g) denote the number of m-cycles of a uniform group element g, and let μ_m=E C_m. Define B_1=E(C_1(C_1-1)) and B_m=E(C_1 C_m) for m>1. These are exactly the ordered twisted traces for two distinguished fixed points (B_1), or one fixed point and one specified m-cycle twist (m B_m), by choosing the m cycle's first vertex and its C_1 fixed point. Mean traces m μ_m use a single m-cycle twist.

**Theorem.** Given N, the traces B_1 and B_(p^j) for every prime p|N and 1<=j<=v_p(N) determine the complete rooted prime-layer word p_1,...,p_l. No mixed-prime cycle-length twists are needed. If p^j=N, B_N=0 automatically because an N-cycle has no additional fixed point, so no out-of-range tuple trace is requested. If all layer primes are distinct, the largest required tuple length is just 1+max p_i. Repetitions require at most 1+max p^v_p(N); this is an upper bound, not a minimality claim.

## Proof
For root prime r, the root action is identity with probability 1/r, giving r independent copies of the inner wreath action. With probability (r-1)/r the root is a full r-cycle; the product of the r independent inner actions is uniform, and its m-cycles lift to rm-cycles. Hence, with symbolic variables X_p for prime p, encode the mean cycles by
```
M(X)=sum_m μ_m prod_p X_p^v_p(m)
    =product_i (1+α_(p_i) X_(p_i)),  α_p=(p-1)/p.
```
This is independent of the ordering. If the root is nonidentity, C_1=0, so it contributes nothing to either marked B. In the identity case, the same-branch term after multiplying by probability 1/r is the inner B, and the distinct-branch term is (r-1) μ_m(inner), because E C_1(inner)=1. This also holds for m=1 with its factorial convention. Therefore
```
B(X)=sum_m B_m prod_p X_p^v_p(m)
    =sum_i (p_i-1) product_(j>i) (1+α_(p_j) X_(p_j)).
```
It is precisely a weighted prefix/suffix ledger: only suffix cycle options survive with a named fixed leaf.

Now restrict to one prime p by setting all other variables zero. Let a=v_p(N). Put Y=1+α_p X_p. The polynomial B_p(X_p)=B_1+sum_(j=1)^a B_(p^j) X_p^j has a unique expansion
```
B_p(X_p)=sum_(k=0)^a w_k Y^k,
w_k=sum_(i: # {j>i:p_j=p}=k) (p_i-1).
```
The w_k are exact nonnegative integers, recoverable by ordinary binomial inversion. The first occurrence of p lies at cumulative prefix weight w_a; the next at w_a+w_(a-1); and so on up to the last at w_a+...+w_1. Reason: the initial block before any p contributes w_a, the block starting at the first p and ending immediately before the next p contributes w_(a-1), etc. All layer increments p_i-1 are positive. Hence all recovered prefix weights across all primes are distinct; sorting them reconstructs the unique original word. This proves the theorem.

For distinct p, B_p/α_p is directly the prefix weight before that layer. Example root-to-leaf 3,5,3 has total factorial fixed-pair trace B_1=8. At prime 3, the coefficients w_2,w_1,w_0=(0,6,2), giving positions 0 and 6; at prime 5, the coefficients w_1,w_0=(2,6) give position 2. Sorting reconstructs 3,5,3 from only pure-power marked twists. The ordinary unmarked cycle means are identical for all permutations of the multiset.

## Replay
Reconstructed all 3,279 words of lengths 1..7 over prime alphabet {2,3,5}, using exact integer binomial inversion after dividing B_(p^j) by α_p^j. Also explicitly enumerated all 3,511 group elements across the small wreaths ([2],[3],[2,3],[3,2],[2,2,3],[2,3,2],[3,2,2]) and [2,2,2] (eight wreath instances total), and checked all 26 pure-power/first-pair moments. The recursion is proved independently of enumeration.

## Three archive joins and peer
- [November neutral-flip recursive ternary atlas](https://github.com/eliottcassidy2000/math/commit/375c0281f1afdf2521300f06c0559dc411a25a71) constructs equal-path-profile tournaments through named module interfaces. Here a marked fixed point and prime cycle recover the actual ordered prime module degrees in regular wreath actions; the result does not identify arbitrary leaf substitutions.
- [March partition/odd-cycle conflict register](https://github.com/eliottcassidy2000/math/commit/146b7752ecb3b83cd8fbd742ad015d948df1cd93) matches disjoint odd-cycle blocks with partition patterns. Our index m is encoded by prime multiplicity rather than partition of an additive size; the mean cycle count forgets order, the marked pair restores it.
- [August mixed triangular quartic moment-five gate](https://github.com/eliottcassidy2000/math/blob/c8cb3cbf941320da532211c07269d9ed263e0bcf/01-canon/theorems/THM-3470-mixed-character-triangular-quartic-moment-five-gate.md) separates finite low-moment ambiguity from an extra decisive read. Here a different mixed moment family recovers the whole ordered hierarchy by exact triangular inversion, not a Keller or factorial-conjecture inference.
- Peer [fourth and fifth wreath traces](https://github.com/eliottcassidy2000/math/commit/b89ddd3de83e68c663ef82bf68a5b05064fad3a2) detects adjacent order swaps via ordinary factorial moments. This proof gives deterministic reconstruction even for arbitrary repeated primes, using the cycle types of the twisted traces rather than only fixed points. The [root perspective](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/rooted-cycle-observations/README.md) motivates retaining one explicit root mark.

No claim of solving Babai's conjecture, recovering A000568 in general, or independently building Lean.
