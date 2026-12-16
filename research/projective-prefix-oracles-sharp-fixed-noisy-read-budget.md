# Exact fixed noisy-read budget on a regular prefix tree

This is the combinatorial observer underlying rank-two named Witt-kernel recovery. A hidden leaf in a depth-d tree is queried with another leaf; the answer is the depth of their last common ancestor. Suppose the root has k₀ children and every later internal node has k children, all leaves at equal depth. Each logical leaf admits at most m physically distinct copies of the same query. Write D=2e+s+1 for e arbitrary wrong replies and s flagged erasures.

The exact minimum fixed nonreread bank exists iff D≤2m. For d=1 the cost is one copy of the bottom-family cost with family size k₀. For d≥2 it is k₀ k^(d−2) times the bottom-family cost with family size k. That local cost for a family of b siblings is

    D even, D=2a:      b a;
    D odd,  D=2a+1:   b(a+1)−1.

The tree may in fact have varying fan-out at each level; then sum these costs over the bottom families of the actual sizes, provided each of the two divergent branches of a nonsibling pair contains a bottom family.

Proof: Give each logical leaf weight equal to the number of its selected physical copies. For sibling targets u,v, their answers differ exactly on those two logical leaves, so w_u+w_v must be at least D. For nonsiblings their differing queries are precisely in the two child subtrees below their separating ancestor that contain them. Each contains at least one complete bottom family, so the sibling lower bounds already suffice. Hence the fixed-bank design decomposes exactly over bottom families. In a family, if D=2a then a on each leaf attains the bound; summing all pair inequalities gives the matching lower bound. For odd D=2a+1 the weights a,a+1,…,a+1 work. If the minimum is a−t with t≥0, every other weight is at least a+1+t, giving no improvement; if all weights exceed a the sum is larger. This proves optimality and the multiplicity requirement. Categorical reply words of distance at least D correct exactly the specified errors/erasures by the usual discrepancy split.

Even with feedback, if 2m≤2e+s a pair of siblings cannot be distinguished: there are at most 2m distinguishing physical probes, so an adversary answers some by erasures and splits the remaining distinguishing replies between the two honest transcripts. No nondistinguishing probe resolves the tie. This is an impossibility at insufficient multiplicity, not an adaptive noisy query minimum in the feasible regime.
