# Two-marker Hamilton cut register: endpoint peeling through eight vertices

Rotation 61/223, crypto-notes directory 035 (theme: reconstruction from observations, only). No cryptographic algorithm or claim. This is an independent finite tournament computation extending the archived endpoint-peeling theorem through six vertices.

## Exact statement
Every labeled tournament on at most eight vertices is uniquely determined by its Hamilton-path count H, named endpoints s_i,e_i and oriented two-path cut register P_{ij}. In fact the following singleton peeling algorithm reconstructs its entire orientation without branching.

For S nonempty and proper, let E(S,i) count Hamilton paths of T[S] ending at i, B(S,j) count those starting at j. Define P_ij=sum_{S: i in S,j not in S} E(S,i)B(V\S,j). A full Hamilton path contributes once at each edge; concatenating such a cut works exactly if i→j. Thus sum_{i→j} P_ij=H-e_i; sum_{i→j}P_ji=sum_j P_ji-H+s_i (the latter is total incoming-cut mass minus the actual incoming contribution). For each vertex list every outgoing-neighbor mask satisfying these two equalities. If a list becomes singleton, enforce opposite membership in every other vertex list. The true mask never disappears. If every list is singleton, uniqueness follows for that register. No comparison of unlabeled signatures is required.

## Exhaustive census
| n | isomorphism representatives | initially ambiguous | maximum ambiguous vertices | still ambiguous after peeling |
|---|---:|---:|---:|---:|
|7|456|116|5|0|
|8|6880|596|6|0|

Generation: start with isolated vertex. For each representative at n-1 and each of 2^(n-1) extension masks, add the named last vertex. Canonicalize by sorting outdegrees then taking the minimum upper-triangular orientation bitmask over all permutations within tied degree classes. This is an exact invariant and retains every class by deleting any vertex. Intermediate counts 1,1,2,4,12,56,456,6880. Peeling is equivariant under relabeling, so this suffices for labeled uniqueness. All arithmetic is exact small integers: P_ij <= n!, H <= n!.

Replay pseudocode:
```
end[1<<i,i]=start[1<<i,i]=1
for S in ascending subset-mask order:
  for i in S:
    for j outside S:
      if i→j: end[S+j,j]+=end[S,i]
      else: start[S+j,j]+=start[S,i]
P[i,j]=sum(end[S,i]*start[all^S,j] for S containing i, excluding j)
H=sum(end[all,*])
e=end[all,*]; s=start[all,*]
for i:
  L[i]=[M subset V\{i}: sum(P[i,j] for j in M)==H-e[i]
           and sum(P[j,i] for j in M)==sum(P[j,i] for j in V)-H+s[i]]
repeat until unchanged:
  for i with len(L[i])==1:
    for j != i:
      remove M from L[j] if (i in M)==(j in unique(L[i]))
assert L[i]==[actual outgoing mask of i] for all i
```
No general reconstruction theorem claimed. A stalled residual would necessarily have all its unfixed vertices carrying at least two mutually compatible candidates; the first possible order is nine.

## Archived connections
- [Endpoint peeling through six](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/rooted-size-change/chan-pak-two-marker-reconstructs-by-endpoint-peeling.md): same equations, extended finite census.
- [Two-arc Hamilton probes and prime hundred gate](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-matching-walk/two-arc-hamilton-probes-and-prime-hundred-gate.md): named cut coupling is stronger than summed probes.
- [Shared-cycle endpoint budget](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/marked-ray-escape/chan-pak-shared-cycle-endpoint-budget.md): end-mark constraints provide a second local budget.
- [Peer signed Vandermonde work](https://github.com/eliottcassidy2000/math/commit/f06ea3825d3e43550a1368abf7c286dce32c0900): analogous need for simultaneous rather than scalar row constraints, not an implication.

