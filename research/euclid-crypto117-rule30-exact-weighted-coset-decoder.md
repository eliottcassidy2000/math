# Exact linear-time weighted decoding and coset polynomials for the Rule30 quotient (117)

Manifest only: 000117-two-weak-make-one-strong, tree 82a748ef820f5a4c68c19a0045e94331154a39c8. Independent public combinatorics; this is a finite prefix topology and not cryptographic analysis or fixed-center Rule30.

The exact read space M of [106](https://github.com/eliottcassidy2000/math/commit/58218ba2d93810db06cfe2339d916d5d22e957e2) gives all component orbits. [116](https://github.com/eliottcassidy2000/math/commit/917e55f17e382f66d0b464e34eec149a9a2f510b) established uniform worst-stride distance. Here every individual coset's weighted distance and complete enumerator can be computed recursively, without enumerating its candidate physical representatives.

## Exact semiring reduction
Fix a layer of observed coordinates S and an affine syndrome, represented by any vector x with that syndrome. Give each coordinate independent unary weights C_i(0), C_i(1) in a commutative semiring. Seek the sum over all representatives y of the product of C_i(y_i). Over polynomials this is the weight enumerator; over min-plus it is minimum additive cost (and store backpointers to reconstruct). The result applies to arbitrary named S, not only full levels.

1. A coordinate not in a complete sibling pair never occurs in the read space; multiply its free total C_i(0)+C_i(1) into the answer.
2. Replace each complete sibling pair by its XOR variable, with unary weights A(0)=C_0(0)C_1(0)+C_0(1)C_1(1), A(1)=C_0(0)C_1(1)+C_0(1)C_1(0).
3. At every grandparent g hit by at least one pair, choose a canonical pair. If there is only one, carry its unary weights up. If both pairs exist, their parity difference e_g is the fixed quartet syndrome read from x. Replace the two weights A,B by W_g(z)=A(z)B(z+e_g) (binary addition in the index).
4. On the smaller coordinate set G(S), recurse with W_g and the target vector whose entries are XORs of the canonical pairs in x. Multiply the free factors. Stop when no pairs remain.

Proof: step 2 is a complete disjoint partition by pair parity. The kernel of the pair derivative consists of the literal quartets, so step 3 imposes all kernel constraints. Under these constraints all lower lifted reads evaluate as their images on the vector z of canonical pair parities. This is exactly the supported-image theorem; no further constraints remain. Recursion gives a bijection between all physical representatives and weighted choices at the reduced state. The contraction at least halves coordinate count, so there are O(|S|) semiring operations (for polynomials the cost of polynomial arithmetic is additional). Across physical layers the read space is the direct sum, so independent layer polynomials multiply, or minimum costs add. Exact orbit-specific distances follow by evaluating each pair of quotient states; known-orbit decoding can minimize across orbit candidates.

## Full-layer covering radius
For a full layer of n=2^k>=4 coordinates the unweighted syndrome covering radius is exactly n/4. Every grandparent has two pairs; if e_g=1 its local cost is one irrespective of canonical z_g, and if e_g=0 the cost is 2 z_g. The lower read code has even weights, so the lower syndrome is unchanged by complementing all z_g. For any allowed z, average the costs of z and its complement: each grandparent contributes exactly one. The smaller cost is <=n/4. Equality is forced by the syndrome with every quartet e_g=1 (any compatible lower syndrome). Thus the full prefix topology of spatial depth t has covering radius sum_(k=2)^t 2^(k-2)=2^(t-1)-1. This is a distance between quotient cosets, before identifying orbit points.

## Exact polynomial replay
For monomial weights C_i(0)=1,C_i(1)=z, enumerate each coset symbolically and check against direct literal enumeration. Full layers 4,8,16 give 2,4,32 cosets, every coefficient matches, covering radii1,2,4.
```python
from collections import Counter,defaultdict
from itertools import product
def mul(A,B):
 C=Counter()
 for a,u in A.items():
  for b,v in B.items():C[a+b]+=u*v
 return C
def add(A,B):return A+B
def readvec(S):
 D={}
 for x in S:
  if x%2==0 and x+1 in S:D.setdefault(x//4,[]).append(x)
 K=[sum(1<<x for x in (4*g,4*g+1,4*g+2,4*g+3)) for g,P in D.items() if len(P)==2]
 for q in readvec(set(D)) if D else []:
  K.append(sum((3<<min(D[g])) for g in D if q>>g&1))
 return K
def coset(S,target,C):
 D=defaultdict(list);used=set()
 for x in S:
  if x%2==0 and x+1 in S:
   D[x//4].append(x);used|={x,x+1}
 Z=Counter({0:1})
 for x in S-used:Z=mul(Z,add(*C[x]))
 if not D:return Z
 W={};T=0
 for g,P in D.items():
  pairs=[]
  for x in sorted(P):
   a,b=C[x],C[x+1]
   pairs.append([add(mul(a[0],b[0]),mul(a[1],b[1])),add(mul(a[0],b[1]),mul(a[1],b[0]))])
  u=min(P);z=((target>>u)^(target>>(u+1)))&1
  if z:T|=1<<g
  if len(P)==1:W[g]=pairs[0]
  else:
   v=max(P);e=z^(((target>>v)^(target>>(v+1)))&1)
   W[g]=[mul(pairs[0][i],pairs[1][i^e]) for i in (0,1)]
 return mul(Z,coset(set(D),T,W))
for n in [4,8,16]:
 S=set(range(n));B=readvec(S);hist=defaultdict(Counter)
 for x in range(1<<n):
  q=tuple((x&b).bit_count()%2 for b in B);hist[q][x.bit_count()]+=1
 count=0
 for q,H in hist.items():
  x=next(x for x in range(1<<n) if tuple((x&b).bit_count()%2 for b in B)==q)
  P=coset(S,x,{i:[Counter({0:1}),Counter({1:1})] for i in S});assert P==H
  count+=1
 print(n,len(B),count, max(min(H) for H in hist.values()))
```

Archive: [weighted Pascal coset fold](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/pascal-coset-weighted-fold-and-cooling.md) computes another recursively folded syndrome over min-plus; [dual weight enumerator forecasts](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-forecast-bank-dual-weight-enumerator.md) distinguishes minimum distance from the whole polynomial; [central coset packet concatenation](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/central-coset-concatenation-multiplies-cyclic-metric-fibers.md) factors physical named supports before pooling. Shannon's common-cut margin majorization likewise optimizes all actual cuts together; this recursion preserves the whole target syndrome rather than treating local constraints as independent. No general arithmetic or prime-specific claim.
