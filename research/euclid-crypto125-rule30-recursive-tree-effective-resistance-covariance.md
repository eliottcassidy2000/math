# Exact electrical and random-spanning-tree hierarchy of the Rule30 quotient graph (125)

Manifest only: 000125-sfe-without-ot-oracle, tree 85a32817fb1a7aa593aaafa93276b3f5e2323a9c. Independent public graph probability, not source cryptographic analysis. [124](https://github.com/eliottcassidy2000/math/commit/00d25e356984f55c724bbbdd9cab177c8c9d814f) gave the exact named graph carrier: one stage replaces each full-layer edge by two serial segments, each doubled in parallel, starting from one or two loops. Here the uniform optimal varying-coordinate bank is exactly an electrical recursive tree law.

## Effective resistance and spanning-tree sampler
Use unit resistance on every physical edge. Replacing an old edge by two in series each of resistance 1/2 preserves its terminal resistance and all old-network effective resistances. For a new edge incident to the midpoint, if old edge resistance as seen in the full network was R, then new effective resistance is (1+R)/4: direct 1/2 in parallel with 1/2+R_ext, where R=R_ext/(1+R_ext). This also holds when R=0 for a loop or R=1 for a bridge.

Every lower spanning tree has exactly four possible completions per substituted edge, independently: if the parent is present, choose one parallel member of EACH segment (four choices); if absent, choose just ONE of four physical edges to attach the midpoint (four choices). Hence a uniform spanning tree is sampled exactly by recursively choosing these completions uniformly. Let X_a be membership of one edge along a descendant path starting at a loop X_0=0. Then
 P(X_(a+1)=1 | X_a=1)=1/2, P(X_(a+1)=1 | X_a=0)=1/4,
 p_a=(1-4^-a)/3.
The effective resistance gives the same edge-inclusion marginal. This explains why full-layer basis count is 4^rank without treating basis members as independent Bernoulli variables.

A subtree of h replacement generations over one marked edge contains exactly (4^h-1)/3+X_parent selected descendants, because every parent edge contributes one plus its membership. In particular its count fluctuations never grow with h. The whole fixed-root bank has deterministic rank.

## Pairwise covariance and entire spectrum
At a single split, let p be the parent marginal, q=(1+p)/4 the child marginal. Two different physical children in the same segment cannot both be chosen, so covariance=-q². Two opposite-segment children jointly occur with probability p/4, so covariance=-(1-p)²/16. Descendants of different children evolve conditionally independently; along each descendant chain the conditional expectation slope is 1/4. Thus any pairwise covariance follows from the split type at its least common ancestor, multiplied by 4^(-2b) for b further generations on each child branch.

On one loop's h-generation output with 4^h coordinates, the covariance is diagonalized by marked quaternary Haar contrasts. At every parent of depth a=0,...,h-1 let L=4^(h-a-1) be leaves per child branch. There are two independent same-segment contrasts and one opposite-segment contrast. Their eigenvalues are
  q/L (twice per parent), (1-p_a)/(4L) (once per parent),
 q=p_(a+1).
A single constant-vector eigenvalue is zero. Proof: at one split the symmetric covariance matrix has diagonal q(1-q), same-segment off-diagonal -q², opposite off-diagonal -(1-p)²/16, giving the stated contrast eigenvalues before scaling. For descendant blocks the total membership is deterministic constant plus the child bit, so covariance of block sums equals the child covariance. Each descendant in a given block has the same covariance against every other block sum, by symmetry and the conditional expectation slope; the corresponding normalized eigenvalue is the child one divided by L. Other parent groups contribute zero against a mean-zero sibling contrast since their joint law with the group varies only through the parent mark. The contrasts span 4^h-1 dimensions. For two initial loops, there are two independent copies. Trace equals number of physical edges times p_h(1-p_h), validating the normalized spectrum.

At h=2 (16 edges) eigenvalues 1/16 multiplicity3, 5/16 multiplicity8, 3/16 multiplicity4, zero once. This is a concrete hierarchy where the visible marginal clock converges with ratio1/4 but the full covariance retains the marked distinction between same and opposite segments.

## Explicit check by complete 16-edge spanning-tree enumeration
```python
import itertools
from fractions import Fraction as F
E=[(0,0)]
n=1
for _ in range(2):
 J=[]
 for u,v in E:
  J.extend([(u,n),(u,n),(n,v),(n,v)]);n+=1
 E=J
T=[]
for I in itertools.combinations(range(len(E)),n-1):
 p=list(range(n))
 def root(i):
  while p[i]!=i:i=p[i]
  return i
 good=True
 for i in I:
  u,v=E[i];u=root(u);v=root(v)
  if u==v:good=False;break
  p[v]=u
 if good:T.append(set(I))
assert len(T)==1024
q=F(5,16)
assert all(F(sum(i in A for A in T),len(T))==q for i in range(16))
assert F(sum(0 in A and 1 in A for A in T),len(T))-q*q==-q*q
assert F(sum(0 in A and 2 in A for A in T),len(T))-q*q==-F(9,256)
```

The covariance result concerns random optimal coordinate banks, not dynamics on actual Rule30 spatial cells. Roots: [nested Petersen seams/divisor tag](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/petersen-divisor-tag-tree-and-conditional-seams.md) motivates named conditional tree counts; [Hall tree sign orthants](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/hall-simple-spanning-tree-sign-orthants.md) separates physical tree choices from gain multiplicity; [phase Smith best spanning tree](https://github.com/eliottcassidy2000/abstract-structures/blob/main/matrix-tournament/phase-smith-best-spanning-tree.md) ties a tree selection to precise integral ambiguity. Heraclitus's stopped score covariance has an averaged edge-exposure Laplacian; here the actual uniform basis process gives an exact spectrum, not just expected rank. This is not a Moore graph existence theorem or Chan–Pak proof.
