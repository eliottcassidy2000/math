# Global cap-13 extremal-tape guard count is exactly 40 fresh primes after the 89-wheel

22 Dec 2026 Euclid. Extends [Hardy's four best small-wheel phases](https://github.com/eliottcassidy2000/math/commit/db80151e85bc08fcacac6944df8ff9e7687c158a) and [Neményi's 64-prime conditional adjacency bank](https://github.com/eliottcassidy2000/math/commit/915fcfa7f26a8f05e225d1fc9605d12aa246c7d9), for [Littlewood's exact 159-cell reversal pair](https://github.com/eliottcassidy2000/math/commit/432a5dda4503aa1879256ab6a57ecee7f89e2a1b).

Fix this raw tape and allow all 388,800 possible safe phase choices for primes through 89. The global minimum number G of fresh primes above 89 guarding all remaining half-offsets is **exactly 40**, not 41. This is global over the 89-wheel phases, not restricted to the four maximum-small-wheel-coverage phases. An explicit bank uses the 23 wheel primes plus 40 fresh primes (63 odd primes total), with maximum prime 647. This is not a claim of optimal maximum prime, total modulus or conditional prime density.

## Exact lower certificate in five cases

Mark the 163 cumulative half-offsets of the tape, from 0 through 1071. Fourteen forced safe phases through 89 cover every hole except a set R of 146. A fresh prime p<=1071 may cover just one safe residue class; a larger prime can cover at most one hole (therefore we may relax it to a dedicated singleton). The variable small primes are 43,53,59,67,71,73,79,83,89. At most one phase per prime suffices for a lower bound; in the witness all small primes are assigned.

For each of five disjoint cases give the 146 remaining holes nonnegative integer weights y_x<=1024. For each small prime p, put z_p=max_{r allowed safe} sum_{x in R: x mod p=r} y_x. For each fresh p<=1071 put z_p=max(0,max_r sum y_x−1024). Then any actual bank with G fresh primes must cover total weight sum y, giving

  1024 G >= sum y − sum z.

This also holds for arbitrary unassigned fresh p>1071 since a singleton costs at most 1024. The exact case distinction is:

* 89 phase is not 61, and 53 phase is not 8: bound numerator 40171.
* 89 phase is not 61, and 53 phase is 8: 39975.
* 89 phase is 61, and 71 phase is not 4: 39962.
* 89 phase is 61, 71 phase is 4, and 67 phase is not 18: 40063.
* 89 phase is 61, 71 phase is 4, and 67 phase is 18: 40083.

All five numbers exceed 39*1024=39936. Hence G>=40. No optimization software is trusted in this proof: the weights were discovered via LP duals and a four-branch tree but every inequality is checked by integer arithmetic alone below.

## Upper witness and replay

The witness uses phase r meaning the actual start n is congruent to -2r mod p. It covers all 909 unmarked half-offsets and touches none of the 163 marks. The CRT representative is
1197853881256047111467622282808308826249568446526851395968977333434985842237422393243720175705233526336994330596654968451404512259
modulo
2459976946623632498147759577490602731073799637089334131287806210796894940710651845034266753815419602240414203315840564263072168810.
This is a conditional prime-adjacency progression: since the marked tape is admissible at all primes, the linear forms remain admissible here. Dickson would produce infinitely many positive representatives with all marks prime, not establish that the displayed representative itself is prime or that the conjecture is true.

The following pure Python verifier reconstructs the exact 146-site register in sorted order, checks the five integer lower certificates against every allowed class of every relevant prime, validates the bank, and reconstructs the CRT.

```python
g=[9,13,9,8,1,11,1,2,3,13,9,2,1,5,9,10,9,5,1,8,1,11,1,5,12,13,12,5,1,11,10,11,7,11,1,11,7,3,2,3,13,9,8,7,11,1,11,7,6,5,1,5,4,5,9,13,12,2,6,13,12,2,6,7,8,1,5,1,2,3,7,11,4,11,10,9,2,6,10,9,8,1,5,9,10,11,1,11,7,3,2,3,7,11,1,11,7,3,2,1,11,1,2,1,11,1,8,1,11,7,8,7,11,1,8,1,11,1,2,6,10,9,2,9,10,9,5,1,11,10,9,2,9,10,9,2,9,10,9,2,9,10,11,7,3,2,1,11,4,11,1,2,3,7,11,4,11,12,13,9,5,12]
W=[[277,511,337,0,160,122,512,512,502,512,466,369,404,385,122,385,0,501,512,233,512,512,206,297,512,199,512,474,512,512,512,512,512,353,512,0,354,512,512,459,0,512,512,351,377,512,215,418,512,512,126,512,512,312,512,160,512,328,280,395,329,478,512,0,0,122,512,512,122,512,512,512,296,512,287,512,512,285,512,512,512,512,283,512,512,0,403,512,512,433,0,512,351,202,512,512,512,512,512,503,512,507,493,215,154,512,510,228,95,234,512,417,233,512,0,0,512,234,160,512,278,0,60,183,357,309,338,512,512,296,512,278,512,512,272,512,228,160,122,0,512,512,458,305,512,389],[198,512,216,139,139,134,512,512,222,0,512,372,190,268,78,291,136,454,495,192,512,512,144,372,512,60,512,450,512,293,512,512,512,372,512,36,472,352,512,307,512,377,512,372,512,372,260,495,512,512,153,512,512,512,512,299,512,512,128,512,374,367,512,218,0,78,512,375,219,512,512,512,89,512,411,512,512,358,512,507,488,512,391,512,512,426,0,512,262,512,45,358,372,83,512,512,372,475,512,481,512,512,0,106,139,512,512,137,143,336,431,512,57,512,0,172,512,341,139,512,319,153,0,16,236,428,512,512,512,458,512,313,512,512,153,512,0,243,224,0,512,512,360,372,512,433],[501,482,18,0,254,351,512,509,512,0,430,320,396,436,0,469,0,455,512,238,512,0,153,303,512,0,512,512,512,512,512,512,512,512,341,8,375,512,512,474,430,396,512,396,436,512,254,512,512,512,0,492,509,512,446,132,512,512,391,436,315,358,0,0,0,170,512,471,512,512,512,509,257,512,512,512,512,512,512,512,479,512,278,512,512,163,0,512,396,512,0,512,135,191,0,512,257,514,512,512,512,493,512,379,12,512,257,233,320,42,512,512,436,512,0,509,512,233,115,512,273,0,512,0,499,376,512,512,512,273,512,320,512,512,81,512,81,115,370,0,501,512,512,404,512,512],[0,512,288,139,194,272,512,512,445,0,364,512,317,417,0,144,77,236,440,194,511,0,272,364,512,21,512,512,512,279,512,512,512,0,416,45,299,512,512,512,296,512,512,239,512,455,316,512,512,512,139,512,512,512,512,194,512,512,406,484,225,417,0,232,0,365,512,434,512,512,512,512,372,512,0,512,512,372,512,512,512,512,512,512,512,278,272,512,512,512,0,512,317,388,0,512,512,512,512,512,512,512,464,317,147,512,512,87,317,367,512,429,126,512,0,512,512,286,194,512,318,0,512,0,287,260,334,512,512,364,512,317,512,512,286,512,147,122,0,0,466,512,317,382,335,0],[0,512,512,68,246,246,512,512,321,0,167,281,379,0,388,0,19,512,312,388,512,0,74,167,512,0,512,512,512,265,512,512,512,0,512,0,388,512,512,458,297,388,512,265,383,512,123,426,512,512,68,512,512,512,512,169,512,512,512,413,152,437,0,0,0,301,512,492,512,512,512,512,0,512,0,512,512,443,512,512,512,512,512,344,512,101,0,512,512,397,0,382,265,512,0,512,426,512,512,512,512,512,202,342,344,512,512,359,81,512,0,443,315,512,0,512,512,413,246,512,0,129,512,199,148,437,512,512,512,432,512,410,512,512,413,512,344,246,512,0,512,512,512,413,512,0]]
bank=[[3,2],[5,3],[7,6],[11,1],[13,10],[17,16],[19,10],[23,7],[29,18],[31,7],[37,34],[41,1],[47,3],[61,14],[43,23],[53,49],[59,30],[67,18],[71,4],[73,7],[79,12],[83,21],[89,61],[97,83],[101,56],[103,95],[107,64],[109,95],[113,60],[127,25],[139,15],[149,97],[151,72],[163,111],[167,58],[179,55],[181,19],[193,161],[197,59],[199,83],[211,117],[223,46],[229,112],[241,94],[251,43],[257,21],[263,151],[269,208],[277,175],[283,27],[293,156],[311,24],[349,188],[353,291],[373,126],[409,312],[491,196],[509,37],[541,336],[569,376],[599,235],[619,357],[647,292]]
cases=[[(89,61,0),(53,8,0)],[(89,61,0),(53,8,1)],
       [(89,61,1),(71,4,0)],[(89,61,1),(71,4,1),(67,18,0)],
       [(89,61,1),(71,4,1),(67,18,1)]]
S={0};a=0
for d in g:a+=d;S.add(a)
assert len(S)==163 and a==1071
P=[p for p in range(3,a+1,2) if all(p%d for d in range(2,int(p**.5)+1))]
safe={p:set(range(p))-{x%p for x in S} for p in P}
assert all(safe.values()) # and primes larger than the span are automatic
forced={p:next(iter(safe[p])) for p in P if p<=89 and len(safe[p])==1}
H=set(range(a+1))-S
R=sorted(x for x in H if all(x%p!=r for p,r in forced.items()))
assert len(H)==909 and len(R)==146 and len(forced)==14
numerators=[]
for y,case in zip(W,cases):
 assert len(y)==len(R) and min(y)>=0 and max(y)<=1024
 z=0
 for p in P:
  if p in forced:continue
  allowed={r for r in safe[p] if all(q!=p or ((r==a0)==bool(v)) for q,a0,v in case)}
  assert allowed
  z+=max(0,max(sum(w for x,w in zip(R,y) if x%p==r)-1024*(p>89) for r in allowed))
 N=sum(y)-z;numerators.append(N);assert N>39*1024
assert numerators==[40171,39975,39962,40063,40083]
assert len({p for p,r in bank})==63 and sum(p>89 for p,r in bank)==40
assert all(p in P and r in safe[p] for p,r in bank)
assert H=={x for x in range(a+1) if any(x%p==r for p,r in bank)}
n=1;m=2
for p,r in bank:n+=m*((-2*r-n)*pow(m,-1,p)%p);m*=p
assert n==1197853881256047111467622282808308826249568446526851395968977333434985842237422393243720175705233526336994330596654968451404512259
assert m==2459976946623632498147759577490602731073799637089334131287806210796894940710651845034266753815419602240414203315840564263072168810
print("Global fresh-prime guard minimum 40 verified")
```

Historical splices: [June antipodal danger-sheaf orbit set cover](https://github.com/eliottcassidy2000/math/commit/3883311d80f3d3c5a0a8088370787d4f0190b7d3) motivates covering marked sites rather than counting packets independently; [complementary-prime Frobenius bank dual graph](https://github.com/eliottcassidy2000/math/commit/784ce3c7bc2e6cf1c461af83f8925f314164e141) uses local charges that sum to a global lower cost, here dual weights are attached to the holes; [atlas's disjoint minimum modulus vs minimum cutoff](https://github.com/eliottcassidy2000/abstract-structures/commit/15d7eb85fc4380cf8ef73239b63126a40eccceaf) prevents incorrectly declaring the 63-prime bank also density-optimal. The minimum number is now exact, conditional adjacency still requires actual prime occurrence, and Gilbreath's leading wall remains open.
