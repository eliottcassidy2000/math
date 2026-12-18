# Later pair obstructions in the cap-291 hub

Extending the [joint census through seven returns](https://github.com/eliottcassidy2000/math/blob/6bf2c2b5ad56f43a309b6c68ba287f2819db7cea/research/gilbreath-hub-depth-four-seven-joint-prime-banks.md), the complete *pair* census at depths 8 through 14 is:
```
depth   permissible primes below cutoff    incompatible pairs
  8        173                               none
  9        198                               none
 10        218                               none
 11        233                               (331,353)
 12        253                               (283,359)
 13        271                               none
 14        290                               (397,587)
```
The bank is selected afresh at each depth. The rows with no incompatible pair are not claims of joint feasibility or even triple feasibility. Each listed pair admits exactly one fewer return jointly than it admits individually at its marked depth.

## Why these particular pairs fail

At depth 11, p=331 has one admissible start residue 290 and p=353 has one, 146. Their eleven phase boxes intersect slot by slot except on **return 5**. At depth 12, the same happens for the unique residues 227 mod 283 and 260 mod 359, with the failure on **return 11**. At depth 14, the unique start 93 mod 397 meets two possible starts mod 587: start 297 fails on **return 12**, and start 523 on **return 5**. Thus its obstruction needs two marked returns to rule out both allowable start pairs; either return on its own misses one of them.

Witnesses one depth below, in the existing word order:
```
331,353: start (108,146), 0,0,0,72,1,0,0,0,0,0
283,359: start (8,260),   0,0,0,0,24,36,0,0,0,15,0
397,587: start (93,122),  0,0,0,0,36,0,0,0,0,0,0,26,0
```
A phase box specifies a single residue start at each prime, not one separately chosen residue at every return. CRT combines these starts after the physical words are fixed.

## Replay

Use the [five-block compiler](https://github.com/eliottcassidy2000/math/blob/97d9112c5e8921cc5d35df01e1e93cdf74ef31e0/research/gilbreath-cap291-hub-five-blocks-exact-next-prime-clock.md), and the functions `collect(O,m)`, `boxes(m)`, and `badPairs` of the linked depth-four-through-seven census. Apply `badPairs(boxes(m))` for m=8,…,14; each prime larger than 180m+1 is automatic by the number of endpoints. For the three named pairs retain the starting residue r when producing a box, and record every slot j where the 108-bit AND of the two phase rows is zero. This yields the single-slot and two-slot certificates above. This is only a wheel phase census, not a statement about actual consecutive primes or the leading Gilbreath wall.
