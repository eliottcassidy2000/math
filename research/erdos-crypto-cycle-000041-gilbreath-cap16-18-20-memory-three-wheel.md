# Cycle 108/223 — 000041: Gilbreath higher cap wheel DAGs, C8 and memory-three

Pinned 000041 title inspires studying multiple difference rounds; independent mathematical finite-state work only. This extends the earlier [cap12/14 high-four bounds](https://github.com/eliottcassidy2000/math/commit/48bfab2302edefadcb72e49c88e53ca6149b6ffb) and [maximum-cone principle](https://github.com/eliottcassidy2000/math/commit/4d7cbe7813614f9bf91351063e7180babb424eab) to a literal even cycle and to third-order windows.

**Results.** For actual consecutive-prime cones with all top gaps<=16 and primes>37, half-gap cells are <=5 after depth34. This cap is exact for prime-tuple local admissibility (a depth33 admissible word attains6). For gaps<=18 or<=20 and primes>13, half-gap cells are <=6 after depths731 and1891 respectively. Those two bounds are coarse acyclic-wheel upper bounds, not sharpness claims. None resolves unbounded gaps or complete binary cleaning at these caps.

## Cap16: literal C8
Half-gaps in [1,8] have ceiling6 at depth>=2 by the prior modulo3 max principle (8=2 mod3). Attaining6 at later depth forces all first differences in {0,6} or {1,7} (first-row ceiling7). The first case forces all top entries into {1,7} or {2,8}; either pair has the same nonzero residue modulo3 so cannot contain even two successive prime gaps above3. Thus all first differences are1 or7. Their top transition graph is C8 (steps1 and boundary jump7), in contrast to cap10's C5. The final output is6 times the Pascal XOR of the boundary-edge indicators.

For W=1155, states (r,x) with x∈[1,8] and gcd(r,W)=gcd(r+2x,W)=1, arc if next gap is adjacent in C8 and endpoint residue allowed:
```
W=105: 158 states,174 arcs,cyclic
W=1155: 1422 states,1416 arcs,DAG,longest 58 arcs
W=15015: 15642 states,14320 arcs,DAG,longest 54 arcs
```
Exhaust all W1155 paths with prefix residue pruning at every prime13 through59 (larger primes cannot obstruct at most60 sites). 52,011 recursion nodes. Counts by depth, starts modulo W retained:
```
depth  admissible high6
31       102       64
32        60       12
33        22        2
34         6        0
35         2        0
36         0        0
```
Beyond36 all longer paths pruned. Hence exact admissible high6 depth33, actual prime ceiling5 from34.

Sharp admissible word, start58 mod1155:
```
8,1,8,7,6,5,4,5,6,7,8,7,8,7,6,5,4,5,6,7,8,1,8,7,6,5,4,5,6,7,8,7,6,5
```
Prefix increments by twice each entry occupy 1,2,4,6,10,12,16,18,21,25,22 residue classes modulo primes2..31, strictly fewer than each prime. Larger primes automatic (35 sites). Direct absolute difference6 at depth33. This is an admissible tuple not a proof of a real consecutive-prime occurrence.

## Caps18 and20: three-entry memory
For half-gap cap9, the prior one-small-gap max principle q5 inverse4 gives high8 only through depth3. Thus ceiling7 from depth4. For cap10, the first-row ceiling8 follows from M=1 mod3; attaining8 forces top alphabet {1,9} or {2,10}. The former has max depth3 by the cap9 argument; the latter alternates by prime residues modulo3 and dies at depth2. Hence cap10 also has ceiling7 at depth>=4. Both have third-row ceiling8.

If a high7 occurs at depth>=4, row4 inputs are all0 or7 by the maximum principle. The third row must therefore lie in {0,7} or {1,8}, with at least two distinct values. This imposes a four-gap local condition. For cap M and l=0,1 make states (r,x,y,z), prime residues before and after each of these three gaps all coprime W. Shift to (r+2x mod W,y,z,w) iff next state exists and
```
abs(abs(abs(x-y)-abs(y-z)) - abs(abs(y-z)-abs(z-w))) ∈ {l,l+7}.
```
Edge bit says whether third difference is l+7. A path of e arcs gives e+3 top half-gaps and a difference cell of depth t=e+2. We only need the longest path for a universal upper cap, even without using Pascal cancellation.

Exact Kahn topological-sort results:
```
M W      l  states  arcs   DAG  longest arcs
9 1155   0   20306  13816  yes  162
9 1155   1   20306  23516   no
9 15015  1  185814 194950  yes  728
10 1155  0   26852  19834  yes  162
10 1155  1   26852  31480   no
10 15015 1  246126 261026  yes 1888
```
All nodes processed in each claimed DAG. Hence the larger branch max depth is 730 or1890, beyond which high7 impossible. To replay: index states lexicographically by (r,x,y,z); generate at most M next-state lookups; count indegrees; visit indegree-zero queue, propagate longest[j]=max(longest[j],longest[i]+1), decrement indegree. Acyclic iff processed equals state count. For cap16, DFS in its graph and retain prefix sums, rejecting any full mod-q coverage as in the previous two sessions. For depth t, boundary-edge parity is the XOR of positions j satisfying j&(t−1)=j.

## Archive roots
- [Split quadratic C8 pencil grammar](https://github.com/eliottcassidy2000/math/commit/3e82e48fa6bd3a243d0bccb0a35fe9f651d3d0d1): C8 is a literal transition carrier here, rather than a numerical analogy.
- [Session33 metagraph memory/full-flip states](https://github.com/eliottcassidy2000/math/commit/22d9284f72ed4b19c486cbc9be814d65b6daccfd): retain 3 overlapping top entries, not independent one-step probabilities.
- [October Apollonius parity cube and window completeness](https://github.com/eliottcassidy2000/math/commit/75473bbbee6f7b8302c8155e3c7aa6ff113e23df): the four-window alphabet gives a concrete increasing-memory hierarchy.
- [Our cap10 C5 wheel theorem](https://github.com/eliottcassidy2000/math/commit/2857c7852525243c2f487d029a15a2e68da41f04) and peer current tournament path rank/run discussions: exact state count and path depth are different invariants (15015 adds states but removes cycles). This is a finite cap hierarchy, not an infinite prime-gap proof.
