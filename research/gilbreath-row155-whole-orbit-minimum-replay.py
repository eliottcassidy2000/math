import json,sympy as s
C=[0,1,2,4,8,14,16,32,64,96,128,256,512,1024,1216,2048,4096,8192,16384,16400]
cats=[[2,3,4,5],[7,9],[8],[0],[10,13,14],[6,18,19],[1,11,12,15,16,17]]
swap=[0,1,3,2,5,4,6]
ci={x:i for i,a in enumerate(cats) for x in a}
pair={}
for i in range(20):
 for j in range(i):
  a,b=ci[i],ci[j];k=min(tuple(sorted((a,b))),tuple(sorted((swap[a],swap[b]))))
  pair.setdefault(k,[]).append((i,j))
P=[len(x) for x in pair.values()]
groups={}
def key(t):
 c=[len(cats[i])-x for i,x in enumerate(t)]
 return min(tuple(t),tuple(t[i] for i in swap),tuple(c),tuple(c[i] for i in swap))
for m in range(1<<15):
 v=[(m&x).bit_count()%2 for x in C]
 if sum(v)!=10:continue
 t=[sum(v[i] for i in a) for a in cats]
 g=groups.setdefault(key(t),{'count':0,'sep':[0]*len(P)})
 g['count']+=1
 for i,a in enumerate(pair.values()):g['sep'][i]+=sum(v[x]^v[y] for x,y in a)
G=list(groups.values())
assert len(G)==20
I=sorted(range(20),key=lambda i:G[i]['count'])
A=s.Matrix([[G[i]['sep'][j]//p for i in I]+[1] for j,p in enumerate(P)])
M,p=A.rref();free=[i for i in range(20) if i not in p];R=[]
for i in range(len(p)):
 v=[M[i,j] for j in free]+[M[i,20]];den=int(s.ilcm(*[x.q for x in v]))
 R.append([I[p[i]],den,*[int(x*den) for x in v]])
F=[I[j] for j in free]
print('free',F,'rows',R,flush=True)
assert F==[2,3,5,9,8,12,4,13,6]
def ceildiv(a,b):return -((-a)//b)
def solve(d):
 tests=0
 for x5 in range(d//480+1):
  if (d-160*x5)%288:continue
  for x9 in range((d-480*x5)//960+1):
   for x8 in range(min((d-480*x5-960*x9)//864,(d-160*x5)//288)+1):
    for x6 in range((d-160*x5-288*x8)//2880+1):
     for x13 in range(d//1800+1):
      for x3 in range((d-1800*x13)//600+1):
       for x4 in range((19*d-2400*x5-2400*x9-4320*x8-8100*x13-21600*x6)//16200+1):
        for x12 in range((19*d-2400*x5-2400*x9-4320*x8-16200*x4-8100*x13-21600*x6)//5400+1):
         v=[0,x3,x5,x9,x8,x12,x4,x13,x6]; tests+=1
         lo=0; hi=(19*d//10-sum(x*G[i]['count'] for x,i in zip(v,F)))//90
         q=[]
         for i,den,a,*rest in R:
          num=rest[-1]*d-sum(x*y for x,y in zip(rest[:-1],v[1:]));q.append(num)
          if a==0:
           if num<0 or num%den:hi=-1;break
          elif a>0:hi=min(hi,num//a)
          else:lo=max(lo,ceildiv(num,a))
         if lo>hi:continue
         for x2 in range(lo,hi+1):
          if all(n-a*x2>=0 and (n-a*x2)%den==0 for (i,den,a,*_),n in zip(R,q)):
           w=[0]*20;v[0]=x2
           for i,x in zip(F,v):w[i]=x
           for (i,den,a,*_),n in zip(R,q):w[i]=(n-a*x2)//den
           assert all(sum(w[i]*G[i]['sep'][j]//p for i in range(20))==d for j,p in enumerate(P))
           return tests,w
 return tests,None
for d in [2400,4800,7200,9600]:
 t,w=solve(d);print(d,t,w,flush=True)
