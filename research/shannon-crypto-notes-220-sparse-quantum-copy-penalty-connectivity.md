# Sparse quantum copy-penalty banks via connectivity and named path transport

## Dedicated 000220 reading

[000220 quantum entropy](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000220-quantum-entropy-new-inequality) obtains a 28-system penalized Zhang–Yeung inequality. Its approximate copying is an entropy statement, not cloning: flatten on disjoint or nested marked spares, use a twice-applied marginal operator to move Schmidt-norm bounds across cuts, glue the state to its conjugate along two spares of each copied conditioning label, and control the postselected norm as well as both marginal norms. Source Step 3 bounds ZY+92 lambda with lambda>708 epsilon, where epsilon=max all within-label directed conditional entropies. Thus its proof gives ZY+65136 epsilon>=0. The all-pair penalty was only one way to bound epsilon. We read intro, sample, gluing, norms, equality, copy-proof and inequality mathematical TeX; the Lean build was not executed. The following shows that a sparse graph of named comparisons can replace the complete penalty without changing the systems or the source's non-Shannon separation. This is not an independent proof of the approximate copy lemma.

## General graph penalty

On a finite collection of distinct quantum systems define a_xy=S(x|y), and choose a simple undirected graph G of measured pairs. For each vertex x let R_x=sum_{y adjacent x}a_xy and Delta_G=sum_x R_x. Weak monotonicity gives a_xy+a_xz>=0 for distinct y,z. If degree>=3, at most one a_xy is negative and R_x>=max_{y adjacent x} a_xy>=0. Indeed when one entry is -h<0 all other entries are >=h; after setting aside the largest, at least degree−2 nonnegative entries cover the negative one. When all are nonnegative the claim is immediate. At degree>=4 the sum of ANY two distinct entries is <=R_x because the remaining at least two entries have nonnegative sum (pairwise nonnegative implies nonnegative total).

The transport inequality for distinct x,y,z,w is

    S(x|z) <= S(x|y)+S(y|z)+S(y|w).

To prove it, SSA gives S(x|yz)<=S(x|y); weak monotonicity gives S(y|xz)>=−S(y|w). Subtract in the chain-rule equality S(x|z)=S(x|yz)+S(y|z)−S(y|xz). This prices the third spare explicitly, rather than pretending quantum conditional entropy is a metric on pair reports.

For a simple path x=v_0,v_1,...,v_L=z, choose for each internal v_i a measured neighbor w_i not in {v_{i-1},z}; possible at minimum degree 3. Iterating transport yields

    a_xz <= a_{v_0 v_1} + Σ_{i=1}^{L−1} (a_{v_i v_{i+1}}+a_{v_i w_i})
          <= a_{v_0 v_1} + 2Σ_{internal v_i}R_{v_i}.

A length-one path is exactly its directed conditional, no extra charge. If min degree>=4, choose w_i additionally distinct from v_{i+1}, possible since at most three neighbors are excluded. The coefficient 2 becomes 1 by the two-entry bound. No positivity of individual conditional entropy was used.

A first corollary: if G is connected and minimum degree at least 3, epsilon_G=max over ALL ordered distinct pairs S(x|z) <=2 Delta_G. If minimum degree>=4 the bound is <=Delta_G. If G is 2-vertex-connected and min degree>=3, use two internally disjoint paths, average the two estimates, and get epsilon_G<=Delta_G.

## Sharper regular connectivity theorem

If G is d-regular and d-vertex-connected, d>=3, any pair x,z has d internally vertex-disjoint paths with distinct first neighbors, including a length-one path if applicable (Menger's theorem; choose all d neighbors). Their first-edge terms sum exactly R_x. Averaging the path bounds and using internal disjointness gives

    epsilon_G <= (2/3) Delta_G  if d=3;
    epsilon_G <= Delta_G/d      if d>=4.

Indeed the averaged bound is R_x/d + (C_d/d)Σ_internal R_{v_i}, with C_3=2 and C_d=1 for d>=4. Unused vertex charges are nonnegative. These are uniform dimension-free sufficient constants; optimality is not asserted. For a 3-regular graph an EPR pair on one edge and all other systems pure gives Delta_G=2 bits and epsilon_G=1, so the best possible coefficient is at least 1/2. A degree-two even cycle fails altogether: pair neighboring systems into EPR pairs along a perfect matching. Each row sees conditionals −1 and +1, so Delta_G=0 while epsilon_G=1. Thus the third local observation is a real quantum obstruction, not just a cosmetic redundancy.

## The 28-system inequality with 84 measurements

Keep source 000220's systems exactly: 6 spares-plus-original for each a,b and 8 for each c,d. On each six-system group choose K_{3,3}, and on each eight-system group the cube Q_3. These are cubic and 3-vertex-connected. Define Delta_sparse by summing S(v_i|v_j) over both directions of every edge of these four named graphs, never between distinct labels. There are exactly 3(6+6+8+8)=84 directed terms, versus 6*5+6*5+8*7+8*7=172 in source Delta. Each group penalty is nonnegative, and the above theorem gives epsilon<=2 Delta_sparse/3. Therefore the source's bound implies

    ZY(a_1,b_1,c_1,d_1) + 43424 Delta_sparse >= 0.

Here 43424=(2/3)*92*708. This again does not follow from SSA and weak monotonicity alone: take the same source Vámos-type polymatroid witness, with each spare treated as its identical label; every within-label conditional is zero, while ZY=-1. Thus the 84-term expression is a genuinely shorter separating inequality conditional only on the source theorem. It needs all the same 28 systems; we have shortened the penalty bank, not the number of physical systems and not solved the four-party entropy cone question. For 4-regular 4-connected choices one instead needs 112 directed terms and coefficient 16284; the graph-degree choice is a concrete read-count/error-price tradeoff.

## Three archived bridges

- [Complementary exchange DAG unit deficit](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/complementary-exchange-dag-unit-defect.md): named comparisons can be charged along an exact transport path. Here the third spare pays specifically for moving a conditional across a middle system.
- [Coherent ranked time tensor](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/coherent-time-tensor-and-ranked-recursion.md): stack the same marked candidate data before combining rows. The disjoint paths are applied to one and the same quantum state; their charges add, not independently chosen marginals.
- [Antipodal clock blind-pair ledger](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/antipodal-clock-untrusted-shallow-ledger.md): an unmeasured pair may hide precisely the next obstruction. Graph-wide 3-connectivity bounds the missing conditional; even cycles exhibit the exact EPR blindness of a two-edge row budget.

The same philosophical resource principle as the earlier marked Gram and boundary-gluing models, now using actual quantum entropy inequalities. Next: characterize optimal sparse graph and edge weights for the best comparison-count/penalty frontier; in the cubic case the universal coefficient is between 1/2 and 2/3. No result about actual quantum state tomography or cryptanalytic applications claimed.
