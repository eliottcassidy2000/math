# Poisson-sparse Rule30 rank: exact infinite trie distribution (112)

Manifest only: notes/000112-quantum-feistel-beyond-birthday, tree 7fdf0874c4c5dd1f70a2e441befee7807432debf. Independent public mathematics, not cryptographic analysis. This treats the joint sparse limit of [110](https://github.com/eliottcassidy2000/math/commit/9f046c2567a40d96c7d803e76984d4de0bbc4ea4), distinct from the sequential limit [111](https://github.com/eliottcassidy2000/math/commit/d70e0d5b51cf08371aa27326eed47a4c2031e243).

Retain each depth-t leaf with probability p=lambda/2^t (t sufficiently large). On the limiting infinite binary trie take K~Poisson(lambda) independent infinite fair binary addresses. At each occupied prefix, keep its pair-lift height l, minimum child height b, and total quotient rank R in its subtree. Every finite set of distinct addresses separates by a finite depth almost surely. Below separation all subtrees have at most one address, contribute zero rank, and have l=0,b=-1 when occupied. Thus extending the depth eventually leaves R unchanged.

## Exact distribution, no infinite recursion
Conditional on K=k, let D_k be the law of (l,b,R). Base D_0=(-1,-1,0), D_1=(0,-1,0). On a nontrivial split i,k-i, child addresses are independent, and the parent is obtained by
 join((l,x,r),(m,y,s)) = (max(0,1+max(x,y)), min(l,m), r+s+max(0,1+min(x,y))).
This follows from the exact rank toll sum of 110: all J_j at a root occur for j=1,...,1+min(x,y). Let E_k be the mixture of join laws weighted by binom(k,i)/(2^k-2) for i=1,...,k-1. With probability q=2^(1-k) all addresses choose the same child. The unary transform is U(l,b,R)=(max(0,1+b),-1,R), and U²(l,b,R)=(0,-1,R) is fixed by U. Summing the geometric delay exactly gives
 D_k=(1-q)E_k+q(1-q)U_*E_k+q²(U²)_*E_k.
This is a finite rational recurrence in k. The entire infinite-depth rank distribution equals the Poisson mixture exp(-lambda) sum lambda^k D_k/k!, with R marginalized.

The original finite depth couples by Poisson placement in the 2^t bins. Its probability of any pair collision is <=lambda²/(2*2^t); without one, all rank signals have stabilized by that depth. Its occupancy probabilities differ from p by at most lambda²/(2*2^(2t)), so a coordinatewise coupling gives total variation error <=lambda²/2^t. For p=1-exp(-lambda/2^t), only the collision term is needed.

## Uniform deterministic rank cap
For a set S at one layer, let B be its complete sibling-pair count and G the grandparents hit by a complete pair. By exact read recursion r(S)=B-|G|+r(G). Inducting gives r(S)<=|S|/3 because |G|>=B/2 and B<=|S|/2; the same calculation yields r(S)<=2B/3. Across layers sum B=K-1 for a nonempty trie; every branch reduces the occupied vertex count by one moving upward. Thus R<=floor(2(K-1)/3), independent of maximum common-prefix length. This also justifies dominated moment convergence under the Poisson coupling.

## First four-address event
For k=4, the first split must be 2+2 (conditional probability 3/7), and each pair must split at the very next bit (probability 1/4 jointly). Therefore P(R=1|k=4)=3/28 and otherwise R=0. No k<4 can carry any motif. Consequently P(R>=1)=lambda^4/224+O(lambda^5) as lambda→0. At k=5, probability R=1 equals 2/7; at k=6 the named law on ranks 0,1,2 is 7255/13888,3159/6944,45/1984. At k=16 the exact mean is approximately 3.0589893; maximum rank 8. A finite-state rather than brute-depth computation.

```python
from fractions import Fraction as Q
from collections import defaultdict
from math import comb
def join(a,b):
 l,x,r=a;m,y,s=b
 return (-1 if max(l,m)<0 else max(0,1+max(x,y)),min(l,m),r+s+max(0,1+min(x,y)))
def U(a):
 l,b,r=a
 return max(0,1+b),-1,r
D=[{(-1,-1,0):Q(1)},{(0,-1,0):Q(1)}]
for k in range(2,17):
 q=Q(2,2**k);E=defaultdict(Q)
 for i in range(1,k):
  w=Q(comb(k,i),2**k)/(1-q)
  for a,v in D[i].items():
   for b,z in D[k-i].items():E[join(a,b)]+=w*v*z
 C=defaultdict(Q)
 for a,v in E.items():
  C[a]+=(1-q)*v;C[U(a)]+=(1-q)*q*v;C[U(U(a))]+=q*q*v
 assert sum(C.values())==1;D.append(C)
 H=defaultdict(Q)
 for a,v in C.items():H[a[2]]+=v
 assert max(H)<=2*(k-1)//3
 print(k,len(C),max(H),float(sum(r*v for r,v in H.items())), (dict(H) if k<=6 else ''))
assert sum(v for a,v in D[4].items() if a[2]==1)==Q(3,28)
```

Roots: [colored quaternary Rule30 trie](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/rule30-colored-quaternary-trie-exact-physical-selector-realization.md) keeps reachability rather than collapsing incompatible histories; [Pascal circuits/cocircuits](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/pascal-trie-all-circuit-and-cocircuit-supports.md) separates minimum support from the full obstruction family; [one-gap tube interpolation register](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/exact-tube-trie-one-gap-degree-register.md) obtains compact exact recursion by keeping only the state next merge needs. Hadamard's peer doubled-tree essential cube supports likewise charge a finite tree by marked branching, but this is a different rank model. No prime adjacency or stationary-center result.
