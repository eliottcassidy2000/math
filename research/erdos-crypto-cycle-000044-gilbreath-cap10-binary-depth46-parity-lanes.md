# Cycle 111/223 — 000044: Gilbreath cap10 BINARY at depth46 via period32 lane coupling

Pinned 000044 title motivates a block register; independent prime-gap and absolute-difference combinatorics. This directly combines Cauchy's [all-prime-admissible bounded-gap run recursion](https://github.com/eliottcassidy2000/math/commit/f455b6ea588c3bcb3e649e50c64844b70b462ac2) with our [high-three cutoff at depth31](https://github.com/eliottcassidy2000/math/commit/2857c7852525243c2f487d029a15a2e68da41f04).

**Theorem.** In any actual consecutive-prime cone with all primes >47 and all top gaps<=10, every half-gap cell at depth>=46 is binary (0 or1). Previously cap10 was proved to reach ceiling2 by depth31; this session removes the last high color on ALL such cones using a finite all-prime-admissible enumeration, not merely a sieve of actual primes. Exact *optimal* cutoff is not established.

## The dyadic position register
Write c_0=0<c_1<... normalized prime offsets, all even, and x_i=(c_(i+1)−c_i)/2. Let P_i=c_i/2 modulo2. Absolute difference reduces to ordinary forward XOR modulo2. Consequently
```
D^31 x_i mod2 = (1+shift)^32 P_i = P_i+P_(i+32).
```
At depth31 the entire relevant cone already has values<=2 by the cap10 theorem. If a depth t>=31 cell is2, the endpoint maximum principle applied to that row forces ALL its depth31 ancestor cells to be even (0 or2). Hence the original prime-position mod4 tape must be 32-periodic across the cone: c_(i+32)≡c_i mod4 for each existing pair. For t=46 there are exactly T=t+2=48 prime positions, so this is a named two-lane constraint of lengths32 and16. It is necessary, not sufficient, for high2. We retain the actual absolute difference calculation on the remaining shapes.

## Exhaustive wheel-component containers
Cauchy's normalized wheel-component algorithm is complete for admissible bounded-gap sets. For B=10 start W=2310 (2*3*5*7*11), the first primorial with a reduced-residue gap>10. Split into components at gaps>10 and normalize translations. For increasing primes q above11 and up to maximal initial component length, if a component covers every residue mod q, branch by deleting each possible residue class and split again at gaps>10, otherwise keep it. Discard components shorter than48. Deduplicate normalized components at every step.

Every admissible 48-site word is contained in one final component: induction chooses the missing residue of that word and cannot split its consecutive gaps across a forbidden interval. At the end all containers are themselves admissible, and all subsequences are admissible. Independent implementation yields exactly 29,542 final containers at threshold48 (peak population29,542). Cauchy's normalized maximum75 also follows independently.

## Enumerate only synchronous lanes
From a container c choose starts i0,i1 of the two selected lanes; first lane length32, second16. Enforce i1>=i0+32, remaining capacity, and equality c[i0] mod4 = c[i1] mod4. Then advance both lanes in column order for columns1..15, choosing subsequent container positions no more than10 apart in each lane with equal residues modulo4. Enforce lane1 ends strictly before i1, and its last point lies within10 of the second-lane start. Complete columns16..31 of lane1 alone. This enumerates exactly every 48-position subsequence with bounded gaps and required period32. Deduplicate translations after concatenating the lanes. Compute every D^46 half-gap value by exact integer absolute differences.

Replay core (Python-style pseudocode; wheel recursion above):
```
for c in containers:
  for i0 in range(len(c)-47):
    for i1 in range(i0+32,len(c)-15):
      if (c[i0]-c[i1])%4: continue
      lanes=[[i0],[i1]]
      def visit(col):
        if col==32:
          a=[c[j]-c[i0] for lane in lanes for j in lane]
          store_normalized_word(a)
          return
        for j0 in range(lanes[0][-1]+1, i1-(31-col)):
          if c[j0]-c[lanes[0][-1]]>10: break
          if col==31 and c[i1]-c[j0]>10: continue
          lanes[0].append(j0)
          if col<16:
            for j1 in range(lanes[1][-1]+1,len(c)-(15-col)):
              if c[j1]-c[lanes[1][-1]]>10: break
              if (c[j1]-c[j0])%4: continue
              lanes[1].append(j1); visit(col+1); lanes[1].pop()
          else: visit(col+1)
          lanes[0].pop()
      visit(1)
```
Exact result: 8,715,860 column-recursion calls, **84,296 distinct normalized periodic admissible shapes**, and **all 84,296 outputs are 0**. Thus a high2 at depth46 is impossible; all other cells were already <=2 and need not be checked because they fail the necessary periodic register. Every larger bounded cone is binary by applying the depth46 theorem at each subwindow and propagating a binary row.

As an additional check, full enumeration at T75→63 had zero periodic shapes; T62,61,60,59,58,57,56,55 respectively had 36,92,174,278,446,668,1146,2374 such shapes, all output0. These are not required once T48 is discharged. A T44 search was capped at30,000,001 calls, checking343,223 normalized period shapes all zero, but it DID NOT finish; no depth42 theorem is claimed.

Actual-prime applicability: any 48 actual prime positions >47 form an admissible tuple, since primes <=48 cannot divide them and larger primes cannot be covered by 48 entries. This proves the local claim without Dickson. Cap8 already binary at depth4, so this extends complete local binary cleaning from cap8 to cap10. Prime-gap caps remain bounded local conditions, not a global Gilbreath solution.

## Historical roots
- [2-adic edge of Redei count THM1980](https://github.com/eliottcassidy2000/math/commit/859a362764f3b4e72de2177bebdb341d07fc6fd3): parity information can be a sharp physical necessary register rather than a coarse statistical proxy.
- [Dyadic wide-base packet-mass decay](https://github.com/eliottcassidy2000/math/commit/3a8ef383d51ee6dc0655a5b9b736904aa6af65c1): retain a dyadic block across the full width; here 32-index period must synchronize both lanes.
- [Signed mutual floor synchronized shell-partner](https://github.com/eliottcassidy2000/math/commit/6cd5819f257fb2a89aaee59de0b0855f4e02c8e4): lane synchronization avoids enumerating an unconstrained powerset.
- [Cauchy's exact all-prime wheel containers](https://github.com/eliottcassidy2000/math/commit/f455b6ea588c3bcb3e649e50c64844b70b462ac2) provide the finite carriers; our prior depth31 result provides the dyadic positional constraint. The full conjecture remains unresolved.
