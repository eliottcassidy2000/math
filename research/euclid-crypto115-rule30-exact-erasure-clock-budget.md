# Exact erasure strength of Rule30 shared clock banks (115)

Manifest only: 000115-reversible-circuits-spectral-gap, tree 9d8f126aff53cc986560508744a9d2aa2464d585. Independent public combinatorics. [114](https://github.com/eliottcassidy2000/math/commit/bbacb07843ecf4e711439c85fa1a44600d1a4b05) gave the no-erasure shared clock optimum. Now named coordinates may be erased; remaining linear quotient reads must distinguish every orbit time for every state. This is not a claim about arbitrary raw-state sensors, physical-error correction or cryptographic circuits.

## Exact distance for any coordinate bank and topology
On each physical layer separately, start with v(x)=1 for selected sites, zero otherwise. At each four-grandchild group z=(z0,z1,z2,z3), send
 v_new=min(z0,z1)+min(z2,z3)
 to its grandparent, and record the toll min(z0,z1,z2,z3). Zero means absent. After a=j-1 iterations the sum of the tolls on that contracted layer is precisely d_j, the fewest erasures of original selected coordinates needed to eliminate ALL J_j motifs ending in that layer. Sum d_j across layers, since supports on different layers are disjoint. The entire clock's exact failure distance is min over j=1,2,4,...,2^(r-1) of these sums.

Proof: v is the minimal deletion cost to destroy one pair-lift support, by induction. Either both grandchildren of a child must survive, so killing that option costs their smaller deletion cost; the two child choices are disjoint and both must be killed, so add. A quartet requires all four branches hence the smallest branch cost kills it. For fixed j on one layer, its possible roots are at one depth and disjoint; sum their minima. The exact stride condition of 114 says failure iff some required index is absent. This establishes the exact min-cut recursion without counting overlapping motif copies as independent.

In particular on the whole full tree with spatial depth t, d_j=(2^(t-2j+1)-1)2^(j-1)=2^(t-j)-2^(j-1), for 2j<=t. The highest required j gives the smallest and thus the full-bank failure distance.

## Redundancy makes the smaller clock scales free
Let j*=2^(r-1), d>=2; require survival under any d-1 coordinate erasures. If there are at least ceil(d/2) disjoint full height-2j* blocks at some physical layer, then the optimal union size is exactly
 d * 2^(j*+1).
Contrast d=1, which costs the extra lower-scale charges in 114. All smaller scales can be made sufficiently robust for free as soon as d>=2. For r=1 use d disjoint quartets if available instead.

Lower bound: a k-generation pair-lift with deletion cost b requires at least 2^k b selected leaves, by induction: each choice needs two child supports and costs at least twice their smaller deletion cost, so sum. Root J_j deletion cost b then requires at least four such (j-1)-generation supports, i.e. 2^(j+1)b. Sum over named roots and layers at the largest j*. This applies even to pruned topology.

Construction of one distance-two high module for r>=2: at the four top-grandchild branches, require pair-lift deletion cost two for j*-1 generations. To implement such a branch, either propagate the requirement to a single option (two cost-two descendants), or split it into both options (four cost-one descendants). Both consume exactly the optimal leaf count. At a split node with remaining k generations, its root is itself a J_k of deletion cost one. Thus allocate splits to at least four distinct nodes at each required smaller j (remaining generations). For j*=2, the four branches immediately split. For j*>=4, before reaching j*/2 there are at least eight live cost-two nodes; split four and propagate the rest. Between consecutive lower dyadic indices at least one generation doubles the remaining population, so there are again at least eight. At the final index one, split every remaining node. All four initial branches retain cost two, and each smaller required motif distance is at least four from disjoint split roots at that index. The entire module costs 2^(j*+2). Take floor(d/2) such disjoint modules; if d is odd add one ordinary top motif. For d>=2, 4 floor(d/2)>=d, so every lower scale meets distance d while the top distance is exactly d. The hypothesis about block availability suffices, but is not asserted necessary.

Example period4: no erasure needs ten sites, one erasure needs sixteen (not twenty), two erasures need twenty-four given enough blocks. For period8, two copies of the weight-32 top cost64 and protect all scales. Constructive checks for j*=2,4,8,16 gave exact top distance2 and lower distances respectively (4), (8,4), (216,4,4), (64984,4,4,4).

```python
def unit(k,x):
 if k==0:return {x}
 return unit(k-1,4*x)|unit(k-1,4*x+1)
def double(j):
 living=list(range(4));S=set()
 wanted={1<<i for i in range(j.bit_length()-1)}
 for k in range(j-1,0,-1):
  n=len(living);split=n if k==1 else 4 if k in wanted else 0
  for x in living[:split]:
   for i in range(4):S|=unit(k-1,4*x+i)
  living=[4*x+i for x in living[split:] for i in (0,1)]
 assert not living
 return S
def costs(S):
 v={x:1 for x in S};out=[]
 while v:
  D={g:[v.get(4*g+i,0) for i in range(4)] for g in {x//4 for x in v}}
  out.append(sum(min(z) for z in D.values()))
  v={g:min(z[:2])+min(z[2:]) for g,z in D.items() if min(z[:2])+min(z[2:])}
 return out
for j in [2,4,8,16]:
 S=double(j);C=costs(S)
 assert len(S)==2**(j+2) and C[j-1]==2
 assert all(C[(1<<i)-1]>=4 for i in range(j.bit_length()-1))
```
For period4 all 65,536 height-four masks were also checked by the weighted contraction: feasible pairs (d1,d2) with minimum weights include (0,1):8, (1,1):10, (2,1):12, (3,1):14, (4,2):16.

Roots: [adversarial prefix deletion hypergraphs](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/adversarial-prefix-deletion-saturates-extra-read-budgets.md), [fault-tolerant parity quotas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/fault-tolerant-parity-guards-paired-pascal-fold.md), [alternating radical erasure code](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/alternating-radical-deletion-code-logarithmic-nullity.md). Fermat's peer optimal raw 17th-row repair for distance six inspired the exact shared-bank robustness rather than just rank. These are different mathematical models.
