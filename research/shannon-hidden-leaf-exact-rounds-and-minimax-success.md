# Hidden leaf distance read: exact rounds, distributions and minimax error

The [complete branching worst-case adversary](https://github.com/eliottcassidy2000/math/commit/7a1697aaff7ab1310aa834c179c2721b791c1dbe) and [irregular shell Strahler theorem](https://github.com/eliottcassidy2000/math/commit/1ba91d794dd0fba977de6e6f9424d9762a1c6262) concern a known rooted tree and a hidden port promised at one depth. Here solve the exact tradeoff between number of adaptive batches and total probes on complete trees, and the full uniform-leaf distribution and bounded-error problem. Oracle is exact integer distance with known additive offset (the stronger oracle); no claim that the formulas automatically transfer to modular or unknown-offset reads.

## 1. Reduction and complete decision-depth law

A leaf is a length-h word over b named symbols. Probing any leaf returns its longest common prefix with the target, because distance=2(h-LCP). An internal probe at depth t is dominated by any deepest descendant: its answer can be computed as min(t,LCP) using the known target depth. A probe outside the posterior is constant, since every posterior is a fixed prefix followed by a set of permitted next symbols and a full remaining subtree. Thus an always-correct strategy can use only informative candidate-leaf probes and stop as soon as one leaf remains.

Under a uniform target all candidate-leaf choices have the same effect by rooted symmetry; the remaining posterior is uniform. Let Q be the number of probes before the posterior becomes singleton. For h>=1 the full probability generating function is

    E z^Q = [(1+z+...+z^(b-1))/b]^(h-1)
              * [z+z^2+...+z^(b-2)+2z^(b-1)]/b.

The last bracket is z for b=2. Proof: at a level with k allowed next symbols, a wrong first symbol spends one query and leaves k-1 options; a matching symbol with remaining depth>0 is also the FIRST probe of the child problem, so it does not spend a separate extra query. If k=1 the digit is inferred. This gives the first h-1 independent uniform 0,...,b-1 contributions. At the terminal level the last untested leaf is inferred, and either of the last two ranks costs b-1. Equivalently the generating function recurrence for depth t>=2 and k>=2 options is F_(t,k)=(k-1)z F_(t,k-1)/k+F_(t-1,b)/k, with F_(t,1)=F_(t-1,b); at t=1 replace the second term by z/k. Solving gives the displayed law. Therefore

    E Q=h(b-1)/2+(b-1)/b,
    max Q=(b-1)h,

agreeing with the peer mean and minimax statements. This is the whole distribution, not just the mean. For binary h it is exactly 1+Bin(h-1,1/2).

## 2. Bounded error (exact optimal success recurrence)

Let D_(h,k)(q) count effective transcript cells of an optimal q-probe policy on a partial root with k permitted children followed by full b-ary depth h-1. A guessed leaf can be correct on at most one target in each cell; since the target is uniform, optimal success probability is D_(h,k)(q)/(k b^(h-1)). Any optimal policy may take a candidate leaf, since other queries are dominated or constant. Every candidate choice gives the same partition up to isomorphism. Consequently D_(h,k)(0)=1 for nonempty state, D_(h,0)=0, D_(0,k)=1 if k>=1, and for q>=1,

    D_(h,k)(q)=1+D_(h,k-1)(q-1)+sum_(t=1)^(h-1) D_(t,b-1)(q-1).

The terms correspond to an exact hit, mismatch at the first digit, and mismatch deeper, respectively. For h=1,k=1 the formula already gives singleton1. This counts actual distinguishable transcripts, not Shannon entropy.

Randomizing an optimal algorithm by a uniformly chosen automorphism of the full tree equalizes its success probability on every target leaf, so the uniform success value is ALSO the worst-target minimax randomized success probability at fixed probe cap q. Upper bound follows by averaging over the uniformly random leaf. Moreover

    P(Q<=q) <= optimal success(q) <= P(Q<=q+1),

because a last guess can instead be verified by one extra candidate-leaf query. Every informative policy has the Q law above. For fixed b>=2, a cap of q=h(b-1)/2+x sqrt[h(b^2-1)/12]+o(sqrt(h)) therefore has minimax success tending to Phi(x) by the ordinary iid uniform-digit CLT. Exact worst-case always-correct complexity and bounded-error complexity are different by a leading factor of two.

## 3. Exact finite-round dynamic program

Let C_R(k,h) be the minimum worst-case TOTAL number of probes with at most R adaptive batches on the same partial root. C_R=0 for a singleton or empty state; C_0=+infinity otherwise. All probes within a batch are fixed before seeing its replies; later batch length may depend on the actual history.

For any residual budget B, define g_B(k,h) as the minimum number of leaf probes in the opening batch such that every residual transcript can be finished by R-1 more batches costing at most B. If C_(R-1)(k,h)<=B, g_B=0. Otherwise let l be the smallest integer in 1,...,k such that C_(R-1)(k-l,h)<=B. Here k-l=0 is empty and always admissible. Then the exact recurrence is

    g_B(k,h)=l max(1,g_B(b,h-1)),
    C_R(k,h)=min_B [B+g_B(k,h)].

Use g_B(b,0)=0. It suffices to take B among finite values of C_(R-1)(j,t) for j<=b,t<=h (step thresholds). Proof: each of the l tested root branches contains >=1 probe and all its possible transcript cells must meet residual budget B. Tests in other branches yield only the common outside distance and supply no information within the chosen branch. Every untested root branch has exactly the same transcript, so their union is a root state of k-l choices. Conversely independently choose the optimal local bank in each of l tested branches, and use the residual strategy associated with the observed transcript. Because branch geometry is identical and C is nondecreasing with k, the smallest admissible l minimizes opening cost. The first batch may also be empty; this is included in the zero branch. This proves the min-max equality.

In particular one batch needs C_1(b,h)=(b-1)b^(h-1) probes: each bottom sibling group permits at most one unprobed leaf. One can take all but one leaf in every such group. For a partial root h>=2 this becomes k(b-1)b^(h-2), and at h=1 it is k-1.

**Binary closed form for every R.** C_R(2,h)=h when R>=h. Otherwise write h=aR+s with 0<=s<R. Then

    C_R(2,h)=(R+s)2^(a-1).

In fact a root with one allowed child is a full tree one level shorter; for given B let t be the greatest subtree height C_(R-1)(2,t)<=B. In the g recurrence exactly one child need be tested at height t+1, both at each higher height. Thus C_R(2,h)=min_{j=1..h} [2^(j-1)+C_(R-1)(2,h-j)], allowing zero first-batch cost when h already possible. Induction identifies this with a partition of h levels among <=R rounds, priced 2^(j-1) for a positive part j. Balanced parts minimize the convex function by integer exchange. This is exact, not simply a proposed balanced probing schedule.

**All b two-batch closed form.** If h=1 the optimum is b-1. For h=2m>=2,

    C_2(b,h)=2(b-1)b^(m-1).

For h=2m+1>=3,

    C_2(b,h)=(b^2-b+1)b^(m-1).

Derive from C_1 above. For B in [C,bC), C=(b-1)b^(t-1), t>=1, g_B(b,h)=b^(h-t-1)(b-floor(B/C)) if t<h. Thus between consecutive threshold values B=jC, 1<=j<=b-1, the objective is linear j C+(b-j)Q, Q=b^(h-t-1), attaining optimum at j=1 or j=b-1. Below B=b-1 the best is b^(h-1)+b-2, dominated except equality when h=2. As t increases, ratio C/Q=(b-1)b^(2t-h), so minimizing j switches once. On the low side j=b-1, Q+(b-1)C decreases at least until the integer immediately below midpoint (by comparing t to t+1). On the high side j=1, C+(b-1)Q increases. For even h compare t=m-1 and t=m; latter gives 2(b-1)b^(m-1), former exceeds it by b^(m-2) when m>=2. For odd h compare t=m and t=m+1; former gives (b^2-b+1)b^(m-1), latter is (b^2-1)b^(m-1), no smaller (tie at b=2). The B>=full one-batch cost case cannot improve. Thus partial-root calibration yields a strict improvement over whole-level splits for odd heights and b>=3.

For example b=3,h=3: one batch18, two batches7 (better than whole-level split2+6=8), full adaptivity6. b=4,h=3 gives 48,13,9. These are exact integer read counts, not phase-modulo claims.

## 4. Independent small verification

Brute-force all first-batch subsets of candidate leaves and partition by their LCP vectors; recurse on literal posterior sets. This returns for (b,h)=(2,3),(2,4),(3,2) respectively [4,3,3], [8,4,4], [6,4,4] for 1,2,3 batches. The finite-state recurrence reproduces these. It computes all b=2..5,h<=10,R<=4 and agrees with the displayed formulas in their ranges. The proof applies without any finite height cutoff.

## Archive crosswalk

- [Adaptive marked-block search sharp prefix tail](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/adaptive-marked-block-search-sharp-prefix-tail.md): the old transcript count yields exact probabilities, not just worst resource. The present ordered prefix oracle gives a closed convolution distribution and a minimax success law by tree automorphisms.
- [Compulsory-star intersection two-batch search](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/compulsory-star-intersection-two-batch-tree-search.md): its tree-edge-cut oracle has a different two-round obstruction. Here leftover untested child subtrees form a shared posterior state, so partial roots reduce the odd-height two-batch tariff.
- [Adaptive observation order versus per-tick capacity](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/adaptive-observation-order-versus-per-tick-capacity.md): distinguishes capacity allocated before observing outcomes from actual observed work. This exact residual-budget recursion permits varying later batch sizes and keeps the worst total.

This is an exact distance-query model for known named trees. The simultaneous line-graph guard width from the Tseitin discussion and residue-offset budget are separate observables; no absolute shtuka, complexity separation or general Erdős proof is inferred.
