# The Mersenne stretch law and compact limiting tree of the Rule30 graphic quotient (127)

Manifest only: 000127-permutable-prp-from-owf, tree cf0d77212fe14bae5cc027b9411e1fe24b38e834. Independent public graph probability, not cryptographic analysis. Following the exact independent four-choice spanning-tree completion of [125](https://github.com/eliottcassidy2000/math/commit/59920acfff8b3bd85b482957f80345bb5f4c4da6), study the actual tree distance between endpoints of a physical edge, including when that edge itself is unselected.

## Exact Mersenne stretch
Let X_h be membership and L_h endpoint tree distance for a fixed physical edge in the hth full refinement over one original loop, X_0=L_0=0. The new joint state obeys:
- if X_h=1, next L=1 and membership is fair;
- if X_h=0, with probabilities 1/4,1/4,1/2 next (X,L) is respectively (1,1),(0,1),(0,2L_h+1).
Proof: a selected parent is replaced by both serial segments; an unselected parent attaches its new midpoint to one endpoint, uniformly by one of its four edge names. For a fixed child segment, attachment at that same endpoint has tree distance one, whereas attachment opposite requires traversing the whole old tree path, every old tree edge having become a path of length two, and then one new edge. This is a genuine physical graph distance law, not an arithmetic use of the source.

Consequently L_h takes values 2^k-1, 1<=k<=h. For 1<=k<=h-1,
 P(L_h>=2^(k+1)-1) = (1-p_(h-k))/2^k, p_a=(1-4^-a)/3,
because reaching that stretch requires the last k opposite-attachment moves, with the starting ancestor unselected. The expected distance is
 E L_h = 1+E L_(h-1)-p_(h-1) = (2/3)h+(4/9)(1-4^-h).
The distribution converges, with exact limiting tails (2/3)2^-k on the Mersenne thresholds; the mean diverges. At depth seven (the current numbered session 127), maximum stretch is literally 127, with probability 3/256. The linked occurrence in past Pascal work is the width128, depth127 sole full-support circuit of the [Pascal cocircuit atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/pascal-trie-all-circuit-and-cocircuit-supports.md); both involve dyadic minus one, but the two mathematical mechanisms are distinct.

## A continuous fractal tree from the integer graph
Use a consistent coupled sample of uniform spanning trees at each refinement (the four-choice sampler). Give every generation-h chosen tree edge length 2^-h. Every old chosen edge is subdivided into two equal segments, preserving the old metric tree exactly. Each old unchosen edge introduces one new pendant edge attached at an old endpoint. Thus these finite real trees embed isometrically into each other. Their union has a compact real-tree completion: distance from any later point to the old tree is at most sum_(k>h)2^-k=2^-h; the finite old tree is compact. The same bound gives constructive total boundedness. The real-tree property survives completion, since finite subsets already lie in some real tree and the four-point condition plus geodesicity passes to limits.

Every realization has upper and lower Minkowski dimension exactly two. At generation h there are V_h=1+(4^h-1)/3 distinct vertices separated in the tree metric by >=2^-h, giving a packing lower bound at that scale. These same vertices form a covering net at radius (3/2)2^-h: old points are at most half an old edge from an old vertex, and later leaves extend by at most 2^-h. Comparison of dyadic consecutive scales proves both dimensions. No Hausdorff dimension or universal tangent distribution is asserted. The continuous object is a random compact tree of exact two-dimensional covering growth, rather than a planar embedding. Its construction is an explicit continuous/discrete merge grounded in actual physical coordinate bases.

## Exact replay
```python
from fractions import Fraction as F
from collections import defaultdict
D={(0,0):F(1)}
for h in range(1,9):
 C=defaultdict(F)
 for (x,l),p in D.items():
  if x:C[1,1]+=p/2;C[0,1]+=p/2
  else:C[1,1]+=p/4;C[0,1]+=p/4;C[0,2*l+1]+=p/2
 D=C
 E=sum(l*p for (x,l),p in D.items())
 assert E==F(2*h,3)+F(4,9)*(1-F(1,4**h))
 for k in range(1,h):
  assert sum(p for (x,l),p in D.items() if l>=2**(k+1)-1)==(1-(1-F(1,4**(h-k)))/3)/2**k
 print(h,E,max(l for x,l in D),D.get((0,2**h-1)))
```

Roots: [3→5 Moore/Pollock/Sierpiński register](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/moore-petersen-fermat-pollock-sierpinski-marked-register.md) distinguishes type fold from incidence; [gasket coarse holes and trivalent clocks](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/sierpinski-holes-cover-parity-and-trivalent-clocks.md) shows why spanning tree versus cycle data must differ; [constant-one Pascal feeder](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/constant-one-pascal-feeder-prefix-optimum.md) retains the exact marked binary address. Hadamard's peer radial Gaussian tree result gives another precise scale transition; here a coupled graph tree metric has a genuine compact continuum limit. This does not prove Collatz, Moore, or stationary-center Rule30.
