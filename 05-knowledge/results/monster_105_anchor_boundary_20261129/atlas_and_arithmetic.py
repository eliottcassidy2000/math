from itertools import combinations,permutations
from math import gcd
P={
'2A':'6A 6D 10A 10C 14A 22A 26A',
'2B':'6B 6C 6E 6F 10B 10D 10E 14B 14C 22B 26B',
'3A':'6A 6C 12A 12C 12E 15A 21A 21B 33B 39A',
'3B':'6B 6D 6E 12B 12F 12G 12H 12I 15B 15C 21D 33A 39C 39D',
'3C':'6F 12D 12J 15D 21C 39B',
'4A':'12A 12B 12D 20A 20C 28B 44A 44B',
'4B':'12C 12G 20B 28A 52A',
'4C':'12E 12H 12I 20F 28C',
'4D':'12F 12J 20D 20E 28D 52B',
'5A':'10A 10B 15A 15B 20A 20B 20D 35A 55A',
'5B':'10C 10D 10E 15C 15D 20C 20E 20F 35B',
'7A':'14A 14B 21A 21C 28A 28B 28C 35A',
'7B':'14C 21B 21D 28D 35B',
'11A':'22A 22B 33A 33B 44A 44B 55A',
'13A':'26A 39A 39B 52A',
'13B':'26B 39C 39D 52B',
}
def order(c):return int(c[:-1])
def witness(a,b):
 return {c for c in set(P[a].split())&set(P[b].split()) if gcd(order(a),order(b))==1 and order(c)==order(a)*order(b)}
def cycles():
 from collections import Counter
 C=Counter(); examples={}
 for S in combinations(P,5):
  if len({order(a) for a in S})!=5:continue
  edges={frozenset((a,b)) for a,b in combinations(S,2) if witness(a,b)}
  if len(edges)!=5 or any(sum(x in p for p in edges)!=2 for x in S):continue
  key=tuple(sorted(order(a) for a in S))
  C[key]+=1
  examples.setdefault(key,next((S[0],*p) for p in permutations(S[1:]) if all(frozenset(((S[0],*p)[i],(S[0],*p)[(i+1)%5])) in edges for i in range(5))))
 assert C=={(2,3,4,5,13):3,(2,3,4,11,13):1}
 print(C)
 for k in C: print(k,C[k],examples[k])
for a,b in zip(('4A','11A','2A','13A','3C'),('11A','2A','13A','3C','4A')):print(a,b,witness(a,b))
cycles()

def integer_checks():
 M={2:46,3:20,5:9,7:6,11:2,13:3,**dict.fromkeys((17,19,23,29,31,41,47,59,71),1)}
 B={2:41,3:13,5:6,7:2,11:1,13:1,**dict.fromkeys((17,19,23,31,47),1)}
 core=(2,3,5,7,11,13)
 C=tuple(M[p]-B[p]-int(p==2) for p in core)
 assert C==(4,7,3,4,1,2) and sum(C)==21
 assert sum(M[p]-B.get(p,0)-int(p==2) for p in M)==25
 assert len(B)==11 and set(M)-set(B)=={29,41,59,71}
 primes={n for n in range(2,98) if all(n%q for q in range(2,int(n**0.5)+1))}
 assert len(primes)==25
 assert {p for p in primes-set(M) if p<71}=={37,43,53,61,67}
 assert {p for p in primes-set(M) if p>71}=={73,79,83,89,97}
 assert 105**2-10**4-1==10**3+3*2**3==2**10
 assert 105**2-1==2**4*13*53 and 105**2+1==2*37*149
 assert 105**2-10**4==25*41 and 21*55==105*11
 def matchings(V):
  if not V: return 1
  return sum(matchings(V[1:i]+V[i+1:]) for i in range(1,len(V)))
 assert matchings(tuple(range(6)))==15 and matchings(tuple(range(8)))==105
integer_checks()
