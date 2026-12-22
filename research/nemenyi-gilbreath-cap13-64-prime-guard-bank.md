# Cap-13 extremal Gilbreath tape: a 64-prime marked adjacency certificate

Dec 22, 2026. Exact finite guard optimization for a fixed small-prime phase bank. Actual attainment remains conditional on Dickson; this does not improve the unconditional maximum length 159 proved by the 53-wheel or the separate actual-prime height fence.

Take the extremal 162-half-gap, span-1071 word from [Littlewood's exact cap-13 census](https://github.com/eliottcassidy2000/math/commit/e639e6a0afab604dd05809656a8e0c9d3fb73f25). With marked normalized offsets S, a safe residue r at an odd prime p covers each unmarked offset j≡r mod p, provided no s in S is congruent to r. Choosing actual start n ≡ -2r mod p makes n+2j composite once n>p while none of the marked forms is identically divisible by p.

A coordinate-wise phase search (heuristic, not global optimality) yielded the following explicit small-prime bank through 163, with only 58 uncovered holes:

    [[3,2],[5,3],[7,6],[11,1],[13,10],[17,16],[19,10],[23,7],[29,18],[31,7],[37,34],[41,1],[43,23],[47,3],[53,8],[59,58],[61,14],[67,18],[71,4],[73,7],[79,12],[83,21],[89,25],[97,94],[101,56],[103,19],[107,97],[109,47],[113,60],[127,72],[131,13],[137,102],[139,15],[149,133],[151,24],[157,64],[163,71]]

Exactly five larger-prime residue packets cover three of those holes; none covers four. They are
    197:151 -> 151,742,939
    233:180 -> 180,646,879
    257:126 -> 126,640,897
    263:151 -> 151,414,940
    277:46  -> 46,600,877

Any 26 larger guards cover at most 2*26+5=57 holes, even before overlaps are counted. Exactly 27 suffice, and the least possible maximum prime among 27-guard covers for THIS small-phase bank is 509. At 27 guards one must use either four disjoint triple packets and 23 disjoint pairs, or all five triples (with union size 14) and 22 pairs disjoint from their union and one another. This exhausts the possibilities: fewer triples cannot cover 58; all other safe phases cover at most two holes. In the five-triple case the single overlap is the site 151, and any further overlap would cause a deficit. Distinct prime labels must be maintained even when two residue packets cover the same pair.

Among 27-guard covers with cap 509, the following larger-prime bank minimizes both the product and the sum (for the fixed small phases; no global phase optimality asserted):

    [[197,151],[233,180],[257,126],[277,46],[491,196],[347,246],[379,38],[211,125],[409,312],[179,178],[439,171],[283,261],[373,301],[173,34],[191,112],[181,93],[293,277],[509,37],[223,53],[269,150],[311,170],[353,291],[367,310],[229,125],[359,325],[271,34],[281,133]]

The product is 2038501754966939937238392931787389752990418335253210582121164212059, sum 8085. The CRT progression for the actual prime start is n ≡ 3052403230212124926083272009378800995861148436835741311442506426644269472240427296732410831149487945989670742824460063386050864139 mod 11754311419827494160429446526023579109093311179381606458102727968959715388352043710301795374523362470842647074598005863652935779790. These are exact integers and n is odd. Every one of the 909 intervening normalized holes is covered, and all 163 marked forms avoid every chosen prime. For unassigned primes >163 there are at most 163 distinct marked residues, strictly fewer than p. For all small primes the marked forms avoid zero by construction. Thus the marked forms on this progression are admissible, and under Dickson infinitely many n>509 produce an actual consecutive-prime 159-cell third-difference run. No claim that the displayed CRT representative itself has the marked primes.

Raw density of this 64-prime bank among odd starts is the reciprocal of the odd-prime product 5877155709913747080214723263011789554546655589690803229051363984479857694176021855150897687261681235421323537299002931826467889895. Condition on the marked forms avoiding all primes in the bank (and any further fixed finite prime screen). The phase bank has probability 1/prod(p-nu_p), nu_p=|S mod p|. The denominator is 691133241597076649729810897633132569980798205097515402100297110002247328071680000000. Relative to the explicit greedy small-phase bank below, the conditioned gain is about 9.12976e10, raw gain about 1.60555e11. This comparison is to a feasible reference, not to the global optimum.

Greedy reference phases and one 31-guard completion:
    [[3,2],[5,3],[7,6],[11,1],[13,10],[17,16],[19,10],[23,7],[29,18],[31,7],[37,34],[41,1],[43,19],[47,3],[53,8],[59,30],[61,14],[67,18],[71,45],[73,7],[79,12],[83,21],[89,25],[97,94],[101,56],[103,95],[107,68],[109,72],[113,35],[127,37],[131,20],[137,102],[139,15],[149,26],[151,117],[157,60],[163,10]]
    [[211,203],[229,24],[251,23],[191,156],[283,27],[389,112],[353,171],[197,46],[199,49],[347,312],[233,13],[467,109],[367,180],[311,43],[269,204],[557,235],[359,122],[431,150],[281,4],[491,196],[241,64],[193,32],[421,294],[523,14],[409,68],[397,357],[379,38],[449,143],[179,66],[419,126],[317,6]]

## Self-contained exact replay

The following replay reconstructs all safe large-prime packets, both cases, and the cap/product/sum optimum without the heuristic phase search. Greedy branch on the uncovered hole of lowest available pair degree. A prime larger than the entire span covers at most one hole and could not appear in a 27-guard solution here, so enumerate all primes through 1071. In the optimum computation every matching shares the same 27-prime budget, and the bound multiplies/sums the cheapest remaining distinct primes ignoring incidence (a relaxation).

```python
from math import prod
g=[9,13,9,8,1,11,1,2,3,13,9,2,1,5,9,10,9,5,1,8,1,11,1,5,12,13,12,5,1,11,10,11,7,11,1,11,7,3,2,3,13,9,8,7,11,1,11,7,6,5,1,5,4,5,9,13,12,2,6,13,12,2,6,7,8,1,5,1,2,3,7,11,4,11,10,9,2,6,10,9,8,1,5,9,10,11,1,11,7,3,2,3,7,11,1,11,7,3,2,1,11,1,2,1,11,1,8,1,11,7,8,7,11,1,8,1,11,1,2,6,10,9,2,9,10,9,5,1,11,10,9,2,9,10,9,2,9,10,9,2,9,10,11,7,3,2,1,11,4,11,1,2,3,7,11,4,11,12,13,9,5,12]
small=[[3,2],[5,3],[7,6],[11,1],[13,10],[17,16],[19,10],[23,7],[29,18],[31,7],[37,34],[41,1],[43,23],[47,3],[53,8],[59,58],[61,14],[67,18],[71,4],[73,7],[79,12],[83,21],[89,25],[97,94],[101,56],[103,19],[107,97],[109,47],[113,60],[127,72],[131,13],[137,102],[139,15],[149,133],[151,24],[157,64],[163,71]]
large=[[197,151],[233,180],[257,126],[277,46],[491,196],[347,246],[379,38],[211,125],[409,312],[179,178],[439,171],[283,261],[373,301],[173,34],[191,112],[181,93],[293,277],[509,37],[223,53],[269,150],[311,170],[353,291],[367,310],[229,125],[359,325],[271,34],[281,133]]
S=[0]
for z in g:S.append(S[-1]+z)
H=set(range(1,S[-1]))-set(S)
def prime(p):return p>1 and all(p%j for j in range(2,int(p**0.5)+1))
assert len(S)==163 and S[-1]==1071 and len(H)==909
for p,r in small:assert prime(p) and all(s%p!=r for s in S)
R=H-{x for x in H if any(x%p==r for p,r in small)}
assert len(R)==58
from itertools import combinations
pack=[]
for p in range(167,1072):
 if not prime(p):continue
 for r in {x%p for x in R}-{s%p for s in S}:
  z=frozenset(x for x in R if x%p==r)
  if len(z)>=2:pack.append((p,r,z))
T=[x for x in pack if len(x[2])==3]
assert len(T)==5 and max(len(x[2]) for x in pack)==3
def search(cap):
 pairs=[x for x in pack if len(x[2])==2 and x[0]<=cap]
 adj={y:[x for x in pairs if y in x[2]] for y in R}
 bestP=bestS=None
 def visit(rest,used):
  nonlocal bestP,bestS
  if not rest:
   if len(used)!=27:return
   P=prod(used);s=sum(used)
   bestP=P if bestP is None else min(P,bestP)
   bestS=s if bestS is None else min(s,bestS)
   return
  opts=min(([a for a in adj[y] if a[0] not in used and a[2]<=rest] for y in rest),key=len)
  for p,r,z in opts:visit(rest-z,used|{p})
 for n in (4,5):
  for ts in combinations(T,n):
   ps={x[0] for x in ts}
   if len(ps)!=n or max(ps)>cap:continue
   Z=set().union(*(x[2] for x in ts))
   if len(Z)+2*(27-n)!=58:continue
   visit(R-Z,ps)
 return bestP,bestS
assert search(503)==(None,None)
assert search(509)==(2038501754966939937238392931787389752990418335253210582121164212059,8085)
bank=small+large
assert len({p for p,r in bank})==64
assert all(all(s%p!=r for s in S) for p,r in bank)
assert all(any(x%p==r for p,r in bank) for x in H)
n=3052403230212124926083272009378800995861148436835741311442506426644269472240427296732410831149487945989670742824460063386050864139
M=11754311419827494160429446526023579109093311179381606458102727968959715388352043710301795374523362470842647074598005863652935779790
assert M==2*prod(p for p,r in bank) and n%2==1 and 0<n<M
assert all((n+2*r)%p==0 for p,r in bank)
```

## Archive mechanisms

* [March 64 tournament tilings and odd-cycle conflict formula](https://github.com/eliottcassidy2000/math/commit/952f7a751356f98769ca37045300109b15ccca49): 64 here is a numerical echo, not a bijection. The actual transferable concept is the named intersection/conflict graph, whose independent packet choices must retain which vertices conflict.
* [June signed lonely-runner orbit-set cover](https://github.com/eliottcassidy2000/math/commit/3883311d80f3d3c5a0a8088370787d4f0190b7d3): local danger covers are constrained by a shared clock, and reversal gives a symmetry between the two extremal prime tapes, not independent choices inside a single tape.
* [Marked Mondrian parity CRT independence](https://github.com/eliottcassidy2000/math/commit/0109ded932f54278830cf89589af4727006a3e30): actual marked residue choices factor on the full CRT period, which directly explains conditioning on surviving residues rather than on raw residues. Neither CRT density nor a conditional prime-tuple prediction is a proof of prime adjacency.

## Comparison with the exact 89-wheel phase census

The selected bank projects to phase tuple (23,8,58,18,4,7,12,21,25) on the nine variable primes through 89. This is phase 0 in [the exact four-optimum 89-wheel census](https://github.com/eliottcassidy2000/math/commit/db80151e85bc08fcacac6944df8ff9e7687c158a). Its 41 fresh primes above 89 have sum 9869, improving that phase's exhibited cap 571 and sum 10995 to cap 509 and sum 9869. Compared with the independent best exhibited cap-509 bank (phase 2), the full raw phase density improves 4.07558507-fold and the full marked-prime-conditioned phase density improves 23.79113988-fold (include the common 89-wheel admissibility factor consistently in both). A complete unpruned search for the fixed phase bank through 163 at cap 509 visits 135 pair-recursion nodes and produces exactly two unordered full covers. The displayed simultaneous product/sum optimum also minimizes the conditioned denominator at that cap; its fresh-prime conditional denominator beyond 163 is 11804484083006506345501485543691301515496719497780264960000. These remain phase-fixed optima, not a solution of the global small-phase/fresh-guard tradeoff.
