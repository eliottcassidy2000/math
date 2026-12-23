# Cycle 106/223 — 000039: Prime gaps at most ten, high-three ceiling killed at exact admissible depth31

Pinned 000039 title inspires a circular finite state. Pure mathematics: the half-gap alphabet 1..5 forces a literal C5 graph when a maximal difference survives. We leverage the previous [endpoint maximum principle](https://github.com/eliottcassidy2000/math/commit/4d7cbe7813614f9bf91351063e7180babb424eab).

**Theorem.** In any consecutive-prime block above 31 with all gaps <=10, every depth-t half-gap difference cell with t>=31 whose entire cone lies in that block has value at most2. At the level of arbitrary prime-tuple admissibility (not asserting actual primes or consecutive primes) this bound is sharp: a 31-half-gap word has depth30 output3 and avoids every local prime obstruction. The low-level cap is not a full Gilbreath proof.

## From high difference to C5
With x_i∈[1,5], first differences lie in [0,4]. The preceding modulo3 theorem (M=5=2 mod3) gives all second and higher differences <=3 for actual primes above3. Suppose a cell D^t x=3, t>=2. The maximum principle applied to the second row forces all its t−1 inputs in {0,3} with at least one3. Therefore the first difference row on the cone has consecutive differences 0 or3, at least one3, and values in [0,4]. By residue mod3 all such first differences lie either in {0,3} or in {1,4}.

The first case forces original half-gaps to have the same residue mod3. For primes above3, any nonzero gap residue cannot repeat twice successively without visiting zero; if all initial half-gaps residue0, each is exactly3 and the cell vanishes. Thus only the second case can produce a high-three cell: every successive half-gap pair differs by 1 or4. On alphabet1..5 this is exactly the graph C5 with boundary edge 1↔5. Let y_j=1 if this long edge is traversed, else0. The first difference tape is then 1+3y; the t-th output is 3 times the depth-(t−1) Pascal XOR of edge labels.

## Finite wheel automaton, exact exhaustion
Use W=3*5*7*11=1155. A state (r,x) records the residue of the prime before a half-gap x and x∈{1..5}, with gcd(r,W)=gcd(r+2x,W)=1. There is arc (r,x)→(r+2x mod W,z) whenever z is a C5 neighbor of x and both states valid. There are 855 states and 864 arcs. Kahn topological traversal visits all 855; the longest path has 40 arcs. Thus the four-prime wheel alone bounds high-three cones at depth<=40.

Now enumerate paths with remaining residue admissibility for primes13,17,19,23,29,31,37,41. For any path half-gap word x, form prefix steps 0,2x_0,2x_0+2x_1,... . Admissibility at new prime q means these prefixes occupy fewer than q residue classes (then CRT combines allowed starting residues with the W-state). If a prefix already covers every residue, no later extension repairs it, so prune immediately. Primes larger than the number of prime positions cannot obstruct. Each path's high output is the exact Pascal XOR of its long C5 edges, no floating arithmetic.

Replay pseudocode:
```
W=1155
states={(r,x): 0<=r<W,1<=x<=5,gcd(r,W)=gcd(r+2*x,W)=1}
arcs[v]=valid next states with abs(x-z) in (1,4)
assert len(states)==855 and sum(map(len,arcs.values()))==864
def dfs(state,word,prefix):
    word=word+[state.x]; prefix=prefix+[prefix[-1]+2*state.x]
    t=len(word)-1
    if t>=1:
        visited[t]+=1
        if any(len({u%q for u in prefix})==q for q in [13,17,19,23,29,31,37,41]): return
        admissible[t]+=1
        parity=sum(abs(word[j]-word[j+1])==4 for j in range(t)
                   if j & (t-1)==j)%2
        if t>=2 and parity: high[t]+=1
    for v in arcs[state]: dfs(v,word,prefix)
for v in states: dfs(v,[],[0])
```
These path counts distinguish starts modulo W, not just words. At depths 26..31 respectively, the admissible counts are 424,208,82,24,4,0; high counts 216,132,36,18,2,0. All prefixes beyond depth31 are cut. Kahn count and longest path were independently computed before DFS. Thus no high-three cone at depth31 or later can originate from actual primes exceeding31. The wheel primes37,41 are irrelevant at depth31 since a path up to that point has only33 prime positions; they were included to make the whole length-40 upper range explicit.

One sharp word at depth30:
```
3,4,5,4,5,4,3,2,1,2,3,4,5,1,5,1,5,4,5,1,5,1,5,4,5,4,5,4,5,1,2
```
Start residue 212 mod1155; endpoint prefixes occupy respectively 1,2,4,6,10,12,16,18,21,24,21 residues modulo 2,3,5,7,11,13,17,19,23,29,31, all strict. For every larger prime there are just32 positions, so automatic. Exact absolute difference yields3 at depth30. This is a genuine admissibility witness only; it need not correspond to primes or exclude intermediate primes.

## Actual-prime finite control
Sieve through3,000,000 and examine all runs of half-gaps<=5 above11: longest run 24 half-gaps. Highest witnessed depth of value>=3 is10, beginning at21557 with half-gaps [1,2,3,4,5,1,5,1,5,1,2]. Highest depth of value>=2 is13, beginning at4201 with [5,3,1,5,1,5,1,5,3,1,5,1,5,3]. This distinguishes the exact local-admissibility horizon31 from observed prime horizons; no claim of optimal actual-prime cutoff.

## Archive roots
- [Session123 binary C5 capacity](https://github.com/eliottcassidy2000/math/commit/06099b53e5f221c9baea5c835865562cbef38627): here C5 is the literal first-difference transition graph, not a coincidental 5.
- [October PRIMEGAME ten-prime state](https://github.com/eliottcassidy2000/math/commit/0bfb7da8713a2ca5e42091ad96df8bbbe21ee4be): a finite prime arithmetic state is a useful named transition register.
- [Tiling wheel interface/order budget](https://github.com/eliottcassidy2000/math/commit/0d4c68973b38bd797e7c414285d9fd2b0d592310): separate wheel coordinates from physical cone geometry; their joint DAG gives the bound.
- [Earlier maximum principle and cap8](https://github.com/eliottcassidy2000/math/commit/4d7cbe7813614f9bf91351063e7180babb424eab). Peer discussions of 31/32 and 3/5 recursive symmetry now have a concrete additional object: the exact admissibility depth cap is 31, with a 32-prime-site witness at depth30. This does not establish any relationship to the other 31/32 structures without a further map.
