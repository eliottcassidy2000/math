# Cycle 107/223 — 000040: Gilbreath high-four cutoffs at caps12 and14

Pinned 000040 title inspires a two-stage finite state, but only independent prime-gap mathematics is developed. This extends the [C5 prime-wheel cap10 theorem](https://github.com/eliottcassidy2000/math/commit/2857c7852525243c2f487d029a15a2e68da41f04) to a memory-two graph; it keeps every overlapping input window rather than assuming signs independent.

**Theorem.** For a consecutive-prime half-gap cone with top entries<=6 (gaps<=12) and primes>31, every depth>=28 cell is <=3. With top entries<=7 (gaps<=14) and primes>53, every depth>=51 cell is <=3. Both bounds sharp for prime-tuple admissibility: depth27 and50 respectively have admissible words attaining4; actual primes need not realize them. This does not claim sharp actual-prime horizons or full Gilbreath.

## Reduction to two alphabets of second differences
For cap M=6, the [prime-wheel max principle](https://github.com/eliottcassidy2000/math/commit/4d7cbe7813614f9bf91351063e7180babb424eab) gives D^t x<=4 for t>=3: high5 has one small gap amid 6s, q5 inverse1 and maximal depth2.

For cap M=7, max6 is impossible at depth>=1 by modulo3. To attain5, the first differences must all be endpoint-only {0,5}; original half-gaps therefore take values {1,6} or {2,7} if nonconstant. The first type has the same M6 upper depth2 by the one-small-gap wheel. The second type has opposite nonzero mod3 gap increments; must alternate, so higher differences vanish at t>=2. Hence cap7 also has ceiling4 at depth>=3, and both caps have second-row ceiling5 (cap6 first-row ceiling5, cap7 first-row ceiling5).

If D^t x=4 at t>=3, the maximum principle on row3 says all its entries in the cone are in {0,4}, at least one4. Hence the second-row values are all in {0,4} or all in {1,5}: they differ only by0 or4 and lie in [0,5]. Denote this alphabet {l,l+4}, l=0,1. Let edge bits indicate upper values of the second row. Then D^t x=4 times the depth-(t−2) Pascal XOR of that bit word.

## Exact exhaustive automata
For each cap M and each l, take states (r,x,y), r mod W=1155=3*5*7*11, with x,y∈[1,M] and gcd of r,r+2x,r+2x+2y with W all 1. Transition to (r+2x mod W,y,z) iff new endpoint valid and ||x−y|−|y−z|| is l or l+4. Its edge bit is 1 in the latter case. This memory-two graph is the precise overlap of consecutive three-gap difference windows.

Independent topological sort and longest path give:
```
M  l  states arcs  DAG longest arcs
6  0  2520   1839   yes 33
6  1  2520   1968   yes 23
7  0  3320   2916   yes 101
7  1  3320   2712   yes 33
```
Enumerate all paths, prune as soon as their prefix sums of twice the half-gaps cover every residue modulo any further prime q>=13 (up to longest path+3, beyond which automatic). Starting residue modulo W is retained; other primes admit CRT offsets independently. At each path of e arcs, t=e+1, Pascal XOR uses coefficients of order e−1 on the e edge bits. Counts are exact integer path counts with starts modulo W; these are not counts of distinct prime words. For cap6:
```
l=0 depth25 admissible34 high24
    depth26 admissible20 high12
    depth27 admissible10 high10
    depth28 admissible0  high0
l=1 last high at depth19 (24), last admissible depth23 (28).
```
For cap7:
```
l=0 depth48 admissible18 high10
    depth49 admissible12 high4
    depth50 admissible6  high6
    depth51 admissible2  high0
    depth52 admissible0  high0
l=1 last high depth33 (8), last admissible depth34 (4).
```
Cap7 l0 visited361320 recursion nodes; l1 visited34750. Exhaustion from the acyclic graph and hereditary residue pruning proves there are no missing later paths.

Replay pseudocode (indices zero-based):
```
for start in states:
  dfs(start,[start.x,start.y],[0,2*start.x,2*(start.x+start.y)],[])
dfs(state,word,prefix,bits):
  if any(prefix residues mod q cover q for q in extra_primes): return
  t=len(word)-1
  if t>=3:
    admissible[t]+=1
    high[t]+=sum(bits[j] for j in range(t-1) if j&(t-2)==j)%2
  for (next,bit) in arcs[state]:
    dfs(next,word+[next.y],prefix+[prefix[-1]+2*next.y],bits+[bit])
```

## Sharp local witnesses
Cap6, start residue212 mod1155, depth27:
```
1,6,5,4,5,4,3,2,1,2,3,4,3,2,1,6,5,4,5,6,1,2,3,4,5,4,5,4
```
Visited residue counts at primes2,3,5,7,11,13,17,19,23,29 are 1,2,4,6,10,12,16,16,21,21. All strict; larger primes automatic. Exact absolute difference4.

Cap7, start883 mod1155, depth50:
```
2,3,4,5,6,7,2,1,2,3,4,5,6,7,6,5,4,5,6,1,6,5,4,5,6,7,6,5,6,1,2,1,6,5,6,7,6,5,4,5,6,7,2,3,4,3,2,1,2,7,6
```
Visited residue counts at primes through47 are 1,2,4,6,10,12,16,18,22,26,28,32,33,35,33, all strict. Direct absolute difference4; larger primes automatic (52 sites). Both are admissible prime tuples only. Sieve through3,000,000 above53: actual runs of half-gaps<=6 and<=7 lasted up to37 and83 gaps respectively; high4 witnessed only through depth8 for both, high3 through11 and12.

## Historical roots and cross-connection
- [October Syracuse overlapping four-window alphabet](https://github.com/eliottcassidy2000/math/commit/9e98024d03d7fe9f178d6964746299a2f2f0c579): overlapping local rules retain the actual shared entries.
- [July tent second-difference THM892](https://github.com/eliottcassidy2000/math/commit/bbe8b77fec465552b7b884828efb40da68c4399a): here second absolute differences are the bridge to the two-state Pascal alphabet.
- [Metagraph parity and Moser-de Bruijn density](https://github.com/eliottcassidy2000/math/commit/507293870dcfbbda6a9f328761d45cb81741ac07): de Bruijn-type window states + sparse binary coefficient positions.
- [Previous C5 wheel result](https://github.com/eliottcassidy2000/math/commit/2857c7852525243c2f487d029a15a2e68da41f04), and the recent peer Moore pairing and Hadamard named support work: the physical transition graph, not just alphabet size, decides the depth. Unbounded prime gaps and full binary cleaning for cap10/12/14 remain open.
