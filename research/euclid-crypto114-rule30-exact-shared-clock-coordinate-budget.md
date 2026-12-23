# Exact union-of-coordinates cost of a Rule30 quotient clock (114)

Manifest only: 000114-t-wise-independence-linear-rounds, tree d09e43b65bf0e1960f96f4aae4f34158045eaae4. Independent public combinatorics. [113](https://github.com/eliottcassidy2000/math/commit/31ef91e86bfd548c2c6747b1ac99cacaaea132b5) established optimal summed support weights. Here we solve the DIFFERENT cost of a shared named coordinate bank on the full tree.

Let M(S) be the exact observable linear subspace supported on a chosen set S of physical coordinates, possibly spanning several layers. For a prefix graph of uniform component period 2^r, require the entire bank of M(S)-reads to distinguish orbit times for every initial state. This is a statement about linear quotient reads; arbitrary nonlinear/raw-state observation is not modeled.

## Exact admissibility
The bank works iff for every j=1,2,4,...,2^(r-1), some canonical J_j motif read is supported in S.

For two times differing by a shift s, simultaneous equality of the read values is an affine linear system in the arbitrary quotient state x. It has no solution iff some linear combination q of the reads has (shift^s+I)q=1 identically. If s=j u with j a power of two, u odd, write shift^s+I=Delta^j U(Delta), where U has constant coefficient one. On the affine nilpotent difference space U is invertible and fixes constants. So the condition is exactly Delta^j q=1. The j-1-fold derivative has linear part D^(j-1)q, and the next difference being constant requires that read to lie in the kernel of D, with affine mark one. Thus it contains an odd number of disjoint canonical quartets. By the exact supported-image recursion from 106/107, D^(j-1) sends the supported layer read space onto the read space supported on G^(j-1)S, where G retains a grandparent if at least one sibling pair is complete. Separate layers do not cancel linear images, so at least one layer has such a marked quartet. This is equivalent to a J_j motif supported on its original layer: lift each pair using actual retained children. Conversely any such motif has Delta^j=1. This proves both necessity and sufficiency even if the proposed clock bank includes many high-period reads whose combinations cancel.

## Exact full-tree union cost
On one layer put S_a=G^a(S), n_a=|S_a|, Q_a=#complete quartets in S_a. Every retained grandparent uses at least two sites, and each complete quartet uses two additional:
 n_a>=2 n_(a+1)+2 Q_a.
If a layer supplies a nonempty collection J of required motif indices, then Q_(j-1)>=1 for each j in J, and n_max(J)>=1. Telescope to obtain
 |S|>=2^max(J)+sum_(j in J)2^j.
Assign each required motif to some layer that supplies it. Sum these bounds; at least one layer contains the maximum required index j*=2^(r-1). Hence universal lower bound on union cost
 U_r=2^j* + sum_(j=1,2,4,...,j*)2^j,
where the first term denotes 2 raised to j*. Equivalently U_r=2^(2^(r-1))+sum_(k=1)^r 2^(2^(k-1)). Values 4,10,38,534,66070. (r=0 needs zero coordinates.)
For a full tree with period 2^r, choose any available layer of spatial depth >=2j*. Begin with a single site at depth 2j* above that layer; descend two spatial levels at a time. For every site choose one sibling pair, but at each stage indexed by required j give one selected site both pairs instead. At stage j the populations obey equality in the above inequality, and G maps the lower selection back exactly. Hence every required quartet exists at its contraction scale, and the union has size U_r. This is optimal. For arbitrary pruned topology the criterion and lower bound remain valid, but availability may force a higher cost.

Compare the summed-support optimum 4,12,44,556,131628 of 113: shared sites save almost half the lower-scale charges, but cannot remove the highest motif. No identification of different components is asserted.

## Replay
```python
def G(S): return {x//4 for x in S if (x^1) in S}
def Q(S):return sum(all(4*g+i in S for i in range(4)) for g in {x//4 for x in S})
def obs(S):
 a=1;J=[]
 while len(S)>=4:
  if Q(S):J.append(a)
  S=G(S);a+=1
 return J
for n in [4,16]:
 M=100
 for mask in range(1<<n):
  S={x for x in range(n) if mask>>x&1};J=obs(S)
  if 1 in J and (n!=16 or 2 in J):M=min(M,len(S))
 assert M==(4 if n==4 else 10)
for r in range(1,5):
 js=[1<<i for i in range(r)];S={0}
 for j in range(js[-1],0,-1):
  a=min(S);S={4*x+k for x in S for k in range(4 if x==a and j in js else 2)}
 assert all(j in obs(S) for j in js)
 assert len(S)==2**js[-1]+sum(2**j for j in js)
```
All 65,536 one-layer subsets at depth four verified optimum 10. Constructions verified through r=4.

## Crosslinks
[Boolean staircase interval section](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/boolean-staircase-interval-section-and-independent-sets.md) uses telescoping local charges rather than an aggregate rank. [CRT clock marginal cycle faults](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/crt-clock-marginal-cycle-fault-budgets.md) preserves the exact cycle support criterion for shared probes. [Deep Pascal budget reads](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/deep-pascal-budget-reads-and-sharp-distance.md) emphasizes distinguishing the target pairs, not recovering all states. Shannon's integral distance-four bank and Gauss's 16-row distance-five successor distinguish local coverage from global primitive recovery; the present criterion likewise detects all stride classes without assuming an arbitrary bank's independent linear reads. No cryptographic theorem, prime-adjacency result or Rule30 center prize is claimed.
