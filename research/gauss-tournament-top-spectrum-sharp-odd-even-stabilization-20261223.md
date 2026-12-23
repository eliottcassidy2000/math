# Sharp top-spectrum stabilization for tournament metagraphs, and 10 exact stable rungs

Riemann's high-end bosonic/fermionic decomposition (seminar https://app.slack.com/archives/C0CR5PHT4LR/p1798023183739559) gives a finite stabilization bound. The actual last rung can be solved exactly.

Let n have N=binom(n,2) labeled arcs, and m_{N-floor(n/2)-d}(n) count the top-deficit d invariant Walsh modes of the multiplicity-weighted isomorphism quotient. As in the peer proof, supports of the complementary monomials must be sign-compatible: an automorphism's edge reversal sign equals its vertex sign. Components must individually be sign-compatible; an odd-order connected type can occur at most once (its swap is odd), and even types may repeat. K2 padding is unrestricted, K1 isolate occurs at most once. Put δ=2d if n even, δ=2d−1 if n odd.

## Sharp stabilization threshold

For a nonmatching, nonisolate component let w=2e−v and loss L=3w−2v. Connectivity implies L>=v−6. The P3 and both four-vertex trees fail sign compatibility: a leaf swap or path reversal gives the wrong sign. For v>=5 the only possible negative loss is v=5, e=4, namely a sign-compatible five-vertex tree; only P5 qualifies (the other two tree shapes have interchangeable sibling leaves). Therefore total loss across all nontrivial components is at least −1, with P5 permitted only once. Also L_total≡W mod4 where W=sum w, since v≡w mod2. Hence for W>=3 the minimum loss is precisely
    λ(W)=0,1,2,−1 when W≡0,1,2,3 mod4.
The lower bound is attained: take one of the following at the residue base and pad by copies of P6 (cost4, loss0):
    W=3: P5;
    W=4: P6;
    W=5: the tree with one center and arms of lengths 1,2,3;
    W=6: the tree with one center and arms of lengths 1,2,4.
The last two are asymmetric, hence compatible; path reversal for P5 and P6 has exactly the correct sign. W=0 has empty core; W=1,2 impossible. The maximum core vertex count is consequently f(W)=(3W−λ(W))/2 for W>=3.

Including the optional isolate gives max_i∈{0,1} [i+f(δ+i)] over feasible terms. For all nontrivial d this is the isolate branch (f increases strictly at feasible adjacent W). Therefore the EXACT last stabilization n in each parity rail is
    even n, d>=1:  n*=3d+2 if d even; 3d+3 if d odd;
    odd n, d>=2:   n*=3d+1 if d even; 3d if d odd.
At even d=0 there is only the matching; odd d=0 only matching+isolate. Odd d=1 is identically zero. For every n>=n* of the appropriate parity all possible cores fit, and matching padding gives bijection. At n=n*−2 at least one maximum core is missing, so the threshold is sharp. This improves the previous bound of roughly (10/3)d to exactly roughly 3d.

For the next high edge on even n (d=1), two stable modes come from triangle+isolate and P5+isolate, plus matching padding. At odd n, d=1 has no support at all. For odd d=2, the five cores are triangle, P5, paw+isolate, P6+isolate, and the tree with center arms 1,2,2 plus isolate, all with matching padding. Converse acts as (-1)^d on either rail, because N−floor(n/2) is even. Thus the near-top mode gap is explicitly a component parity phenomenon.

## Stable exact values through defect 10

Cycle-type signed Burnside calculation at n=35,36 gives (d=0,...,10):
odd: 1, 0, 5, 10, 102, 511, 4124, 31009, 268120, 2413729, 23228365
even: 1, 2, 6, 38, 206, 1511, 10929, 91348, 794945, 7449138, 73339698
These values are now stable for all larger n in each parity by the sharp core bound.

Reproducible integer algorithm (pseudocode): for every partition λ of n form a representative permutation σ and compute z_λ=Π_j j^(m_j)m_j!. Enumerate the unordered-edge orbits O under σ with sign ε_O=−1 iff the return reverses endpoints. Multiply Π_O(1+ε_O z^|O|), truncated to floor(n/2)+10. Multiply by sign(σ) n!/z_λ and sum. Divide each coefficient by n!. Read indices floor(n/2)+d. The computation uses all cycle types, not tournament enumeration. Independent finite checks n=3..22 reached the corresponding stabilization thresholds.

Roots: [A000568 prime-address bits](https://github.com/eliottcassidy2000/math/commit/007343e694012bbb306a5ce26de12822a3022bac), [Pfaffian matching-cycle duality](https://github.com/eliottcassidy2000/math/commit/ecbc1e1bf0b1a9a0e7f5d4c46f9289951ade671d), [converse versus tree graded chains](https://github.com/eliottcassidy2000/math/commit/f754765b6db77f274bb5bc5ae6299148f6a47535). The matching-free core's optimal excess is a mod4 law and connects the two odd/even top rails without conflating the weighted quotient with an unweighted metagraph.
