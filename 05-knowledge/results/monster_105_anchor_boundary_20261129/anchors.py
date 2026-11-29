from itertools import combinations, permutations
from collections import Counter,defaultdict
ROWS=(
'111111100000001110001111000100111010011101101011101010011101000100111010010111110100010110001011001010101',
'111111100000001110001111000100111010011110100111100110101101001000111001010111110100100110101011001010101',
)
def unpack(row):
 a=[[0]*15 for _ in range(15)]
 for (i,j),v in zip(combinations(range(15),2),map(int,row)):
  a[i][j]=v
  a[j][i]=1-v
 assert all(sum(r)==7 for r in a)
 assert {sum(x*y for x,y in zip(a[i],a[j])) for i,j in combinations(range(15),2)}=={3}
 return a
A,B=map(unpack,ROWS)
PI=(0,10,9,13,12,14,11,8,1,2,7,3,5,6,4)
assert all(A[i][j]==B[PI[j]][PI[i]] for i,j in combinations(range(15),2))
def signatures(a,k,ext_words=False):
 data=Counter()
 words=defaultdict(set)
 marked=defaultdict(set)
 lens=range(k)
 edges=list(combinations(lens,2))
 for w in combinations(range(15),k):
  outside=[j for j in range(15) if j not in w]
  adj={j:tuple(a[i][j] for i in w) for j in outside}
  for p in permutations(lens):
   code=0
   for i,j in edges:code=2*code+a[w[p[i]]][w[p[j]]]
   tags=sorted((sum(bits[i]<<(k-1-r) for r,i in enumerate(p)),j) for j,bits in adj.items())
   key=(code,tuple(q for q,_ in tags))
   data[key]+=1
   if k==5: marked[key].add(w)
   if ext_words and len(set(key[1]))==len(outside):
    order=[j for _,j in tags]
    word=0
    for i,j in combinations(order,2):word=2*word+a[i][j]
    words[key].add(word)
 return data,words,marked
def run():
 x,ax,_=signatures(A,4,True); y,by,_=signatures(B,4,True)
 assert x==y and len(x)==664 and sum(x.values())==32760
 assert ax.keys()==by.keys() and len(ax)==104
 assert Counter((len(ax[k]),len(by[k])) for k in ax)=={(6,6):80,(10,10):24}
 assert all(not(ax[k]&by[k]) for k in ax)
 assert sum(x[k] for k in ax)==630*24
 print('quartets: 664 signatures, 104 resolve, with 12 or 20 completions')
 x,_,ax=signatures(A,5);y,_,by=signatures(B,5)
 assert len(x)==len(y)==14240 and len(x.keys()&y.keys())==9920
 for s,t,marks in ((x,y,ax),(y,x,by)):
  unique=s.keys()-t.keys()
  assert len(unique)==4320 and sum(s[k] for k in unique)==90720
  exclusive=set().union(*(marks[k] for k in unique))
  assert len(exclusive)==756
  mat=A if s is x else B
  hist=Counter()
  for w in combinations(range(15),4):
   cols={tuple(mat[i][j] for i in w) for j in range(15) if j not in w}
   if len(cols)==11:
    hist[sum(tuple(sorted((*w,j))) in exclusive for j in range(15) if j not in w)]+=1
  assert hist=={0:140,1:315,2:105,3:70}
 print('quintuples: 756 distinguish per type; 490 of 630 resolving quartets can extend')
def paths(a):
 out=[sum(x<<j for j,x in enumerate(r)) for r in a]
 F=(1<<15)-1
 dp=[[0]*15 for _ in range(F+1)]
 for i in range(15):dp[1<<i][i]=1
 for s in range(1,F+1):
  for i,count in enumerate(dp[s]):
   nex=out[i]&~s if count else 0
   while nex:
    b=nex&-nex
    dp[s|b][b.bit_length()-1]+=count
    nex^=b
 return sum(dp[F])
assert paths(A)==paths(B)==198335025
if __name__=='__main__':
 run()
