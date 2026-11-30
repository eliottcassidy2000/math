from collections import Counter
from itertools import combinations

def path_count(A):
 n=len(A); f=(1<<n)-1; dp=[[0]*n for _ in range(1<<n)]
 for i in range(n):dp[1<<i][i]=1
 for m in range(1,1<<n):
  for v,x in enumerate(dp[m]):
   if not x:continue
   mask=A[v]&(f^m)
   while mask:
    t=mask&-mask;mask-=t
    dp[m+t][t.bit_length()-1]+=x
 return sum(dp[-1])
def family(cycles):
 n=1+max(max(c) for c in cycles)
 E={}
 for c in cycles:
  for a,b in zip(c,c[1:]+c[:1]):
   p=(min(a,b),max(a,b)); d=a<b
   assert p not in E or E[p]==d
   E[p]=d
 pairs=list(combinations(range(n),2));free=[p for p in pairs if p not in E]
 out=Counter();wit={}
 for k in range(1<<len(free)):
  A=[0]*n
  for (i,j),d in E.items():
   if d:A[i]|=1<<j
   else:A[j]|=1<<i
  for t,(i,j) in enumerate(free):
   if (k>>t)&1:A[i]|=1<<j
   else:A[j]|=1<<i
  h=path_count(A);out[h]+=1;wit.setdefault(h,A)
 return min(out),len(out),sum(out.values()),wit[min(out)]

from itertools import permutations

def flip(A,F):
 B=A[:]
 for i,j in F:
  B[i]^=1<<j; B[j]^=1<<i
 return B

def odd_inventory(A):
 C=[(S[0],)+P for k in (3,5,7) for S in combinations(range(len(A)),k)
    for P in permutations(S[1:]) if all(A[x]>>y&1 for x,y in zip((S[0],)+P,P+(S[0],)))]
 hist=Counter(map(len,C))
 pairs=Counter(tuple(sorted((len(s),len(t)))) for s,t in combinations(C,2) if set(s).isdisjoint(t))
 return [hist[i] for i in (3,5,7)],[pairs[(3,3)],pairs[(3,5)]]

def pack(m,ds=0):
 E={tuple(sorted((i,(i+1)%m))) for i in range(m)}
 E|={(i,i+3) for i in range(ds)}
 z=0
 for s in range(1<<m):
  if all(not(s>>i&1 and s>>j&1) for i,j in E):z+=2**s.bit_count()
 return z

def main():
 assert all(pack(m)==2**m+(-1)**m for m in range(3,14))
 dials=[pack(6,i) for i in range(4)]
 assert dials==[65,61,57,53]
 print('six marked choices, opposing chords:',dials)
 cases=[
 ((0,1,2),(0,3,4)),
 ((0,1,2),(0,3,4),(0,5,6)),
 ((0,1,3),(1,2,4),(2,0,5))]
 for c,want in zip(cases,(9,31,29)):
  a,b,k,w=family(c)
  assert a==want
  print('marked triangle family, orientations, min ordinary H, witness:', c,k,a,w)
 A=[102,252,248,241,225,192,128,1];E=list(combinations(range(8),2))
 e,f=(0,4),(5,7)
 assert all(path_count(flip(A,[g]))!=57 for g in E)
 twos=[(x,y) for x,y in combinations(E,2) if path_count(flip(A,[x,y]))==57]
 assert twos==[(e,f),((1,4),(6,7))]
 for fs,expected in [((),63),((e,),61),((f,),71),((e,f),57),((e,(0,3)),65)]:
  B=flip(A,fs)
  C,D=odd_inventory(B)
  value=path_count(B)
  assert value==expected==1+2*sum(C)+4*sum(D)
  print('eight-core edit, H, odd cycles, disjoint odd pairs:',fs,value,C,D)
 assert min((48-j)**2-(27+3*j) for j in range(14))==1159
 dial=[21+36+s for s in (0,4,6,8)]
 assert dial==[57,61,63,65]
 print('Moore common support detour lengths:',dial)
if __name__=='__main__':
 main()
