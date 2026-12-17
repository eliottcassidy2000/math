"""Exact verifier: Python 3, NumPy, SymPy, and a C++17 compiler."""
from itertools import combinations, permutations
import pathlib, subprocess, tempfile
import numpy as np
import sympy as sm
P=list(combinations(range(16),2))
types={}
for s in range(16):
 for g in range(1,16):
  W=[]
  for a in range(16):
   value=1
   for j in range(4):
    if (g&a)>>j&1: value=value*max(1,s+1-4*j)%4
   W.append(value)
  col=tuple(W[a]!=W[b] for a,b in P)
  if any(col): types.setdefault(col,(s,g))
A=np.array(list(types),dtype=np.int64).T
types=list(types.values()); N=A.shape[1]
pc=int.bit_count
wmap={'110':3,'120':4,'220':8,'232':3,'332':5,'343':3}
w=np.array([wmap.get(str(min(pc(a),pc(b)))+str(max(pc(a),pc(b)))+str(pc(a&b)),0) for a,b in P])
gap=96-w@A
assert np.all(gap>=0)
J=np.flatnonzero(gap==0); II=np.flatnonzero(w)
M=A[np.ix_(II,J)]; den=10944
Bq=den*(sm.Matrix(M.T@M).inv()*sm.Matrix(M.T))
assert all(v.q==1 for v in Bq)
B=np.array(Bq.tolist(),dtype=np.int64)
assert np.array_equal(B@M,den*np.eye(len(J),dtype=int))
Q=np.flatnonzero(gap)
prim=np.array([ [0,1,4,3,2][pc(types[i][1])] for i in J],dtype=int)
assert np.all(A[:,J]@prim>=24) and np.sum(prim)==42
weights=np.r_[w[II],gap[Q]]
coeff=np.c_[B,-B@A[np.ix_(II,Q)]]
def ceildiv(a,b): return -((-a)//b)
def bounds(d,m):
 S=96*m-168*d
 lo=np.zeros(N,dtype=np.int64);hi=np.full(N,m,dtype=np.int64)
 for k,j in enumerate(J):
  lo[j]=max(0,min(ceildiv(int(d*prim[k]*den*ww+24*S*c),24*den*int(ww)) for c,ww in zip(np.r_[coeff[k],0],np.r_[weights,1])))
  hi[j]=min(m,max(int(d*prim[k]*den*ww+24*S*c)//(24*den*int(ww)) for c,ww in zip(np.r_[coeff[k],0],np.r_[weights,1])))
 for j in Q:hi[j]=min(m,S//gap[j])
 return lo,hi
def validextract(d,m):
 lo,hi=bounds(d,m)
 if np.any(lo[J]<prim):return False
 z=A[:,J]@prim; S=96*m-168*d
 qb=np.c_[A[:,J]@B,-A[:,J]@B@A[np.ix_(II,Q)]+den*A[:,Q]]
 for k,g in enumerate(z):
  if g==24:continue
  if min(ceildiv(int(d*g*den*ww+24*S*c),24*den*int(ww)) for c,ww in zip(np.r_[qb[k],0],np.r_[weights,1]))<d-24+g:return False
 return True

# Verify the color permutation used in all search branches.
cols={tuple(x) for x in A.T}
loc={ab:i for i,ab in enumerate(P)}
for perm in permutations(range(4)):
 def f(x):return sum(((x>>i)&1)<<perm[i] for i in range(4))
 permrows=[loc[tuple(sorted((f(a),f(b))))] for a,b in P]
 assert {tuple(x) for x in A[permrows].T}==cols
singletons=[types.index(z) for z in [(1,1),(5,2),(9,4),(13,8)]]
assert singletons==[0,1,5,15]

good={0,6,10,14,18,22,23}
def formula(d):
 return ceildiv(7*d,4)+int(d%24 not in good)+(d==1)

seeds={1: [0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0], 2: [0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 0, 0, 0, 0, 0, 0, 0], 3: [0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 0, 0, 0, 0, 0, 0, 0, 1, 0, 1, 1, 1, 0, 0, 0, 0, 0, 0, 0], 4: [0, 1, 1, 0, 0, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 0, 0, 0, 0, 0, 0, 0], 5: [0, 1, 1, 0, 0, 1, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 2, 1, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0], 6: [0, 0, 1, 0, 0, 0, 1, 1, 0, 0, 0, 1, 0, 0, 0, 0, 1, 1, 0, 1, 0, 0, 0, 0, 0, 1, 0, 1, 1, 1, 0, 0, 0, 0, 0, 0, 0], 7: [0, 1, 1, 0, 0, 1, 1, 1, 0, 0, 0, 1, 0, 0, 0, 1, 2, 1, 0, 1, 0, 0, 0, 0, 0, 1, 0, 0, 1, 1, 0, 0, 0, 0, 0, 0, 0], 8: [0, 1, 2, 0, 0, 0, 1, 2, 0, 0, 0, 1, 0, 0, 0, 0, 1, 2, 0, 1, 0, 0, 0, 0, 0, 1, 0, 1, 1, 1, 0, 0, 0, 0, 0, 0, 0], 9: [0, 1, 2, 0, 0, 1, 2, 1, 0, 0, 0, 1, 0, 0, 0, 1, 2, 1, 0, 1, 0, 0, 0, 0, 0, 1, 0, 1, 1, 1, 0, 0, 0, 0, 0, 0, 0], 10: [0, 0, 2, 0, 0, 0, 2, 2, 0, 0, 0, 2, 0, 0, 0, 1, 2, 2, 0, 2, 0, 0, 0, 0, 0, 1, 0, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0], 11: [0, 1, 2, 0, 0, 1, 2, 1, 0, 0, 0, 1, 0, 0, 0, 1, 3, 2, 0, 2, 0, 0, 0, 0, 0, 1, 0, 1, 1, 2, 0, 0, 0, 0, 0, 0, 0], 12: [0, 1, 2, 0, 0, 1, 3, 2, 0, 0, 0, 1, 0, 0, 0, 0, 2, 2, 0, 2, 0, 0, 0, 0, 0, 1, 0, 2, 2, 1, 0, 0, 0, 0, 0, 0, 0], 13: [0, 1, 3, 0, 0, 1, 3, 2, 0, 0, 0, 1, 0, 0, 0, 1, 3, 2, 0, 2, 0, 0, 0, 0, 0, 1, 0, 1, 2, 1, 0, 0, 0, 0, 0, 0, 0], 14: [1, 1, 2, 0, 0, 1, 2, 2, 0, 0, 0, 2, 0, 0, 0, 1, 2, 2, 0, 2, 0, 0, 0, 0, 0, 2, 0, 2, 2, 1, 0, 0, 0, 0, 0, 0, 0], 15: [1, 1, 3, 0, 0, 1, 3, 2, 0, 0, 0, 2, 0, 0, 0, 1, 3, 2, 0, 2, 0, 0, 0, 0, 0, 1, 0, 2, 2, 2, 0, 0, 0, 0, 0, 0, 0], 16: [1, 1, 3, 0, 0, 1, 3, 2, 0, 0, 0, 2, 0, 0, 0, 1, 3, 2, 0, 2, 0, 0, 0, 0, 0, 2, 0, 2, 2, 2, 0, 0, 0, 0, 0, 0, 0], 17: [1, 1, 3, 0, 0, 1, 3, 3, 0, 0, 0, 2, 0, 0, 0, 1, 3, 3, 0, 2, 0, 0, 0, 0, 0, 2, 0, 2, 2, 2, 0, 0, 0, 0, 0, 0, 0], 18: [1, 1, 3, 0, 0, 1, 3, 3, 0, 0, 0, 2, 0, 0, 0, 1, 3, 3, 0, 3, 0, 0, 0, 0, 0, 2, 0, 2, 2, 2, 0, 0, 0, 0, 0, 0, 0], 19: [1, 1, 4, 0, 0, 1, 4, 3, 0, 0, 0, 2, 0, 0, 0, 1, 4, 3, 0, 3, 0, 0, 0, 0, 0, 2, 0, 2, 2, 2, 0, 0, 0, 0, 0, 0, 0], 20: [1, 1, 4, 0, 0, 1, 4, 3, 0, 0, 0, 2, 0, 0, 0, 1, 4, 3, 0, 3, 0, 0, 0, 0, 0, 2, 0, 2, 3, 2, 0, 0, 0, 0, 0, 0, 0], 21: [1, 1, 4, 0, 0, 1, 4, 3, 0, 0, 0, 3, 0, 0, 0, 1, 4, 3, 0, 4, 0, 0, 0, 0, 0, 2, 0, 2, 3, 2, 0, 0, 0, 0, 0, 0, 0], 22: [1, 0, 4, 0, 0, 1, 4, 4, 0, 0, 0, 3, 0, 0, 0, 1, 4, 4, 0, 4, 0, 0, 0, 0, 0, 3, 0, 2, 3, 1, 0, 0, 0, 0, 0, 0, 0], 23: [1, 1, 4, 0, 0, 1, 4, 4, 0, 0, 0, 3, 0, 0, 0, 1, 4, 3, 0, 4, 0, 0, 0, 0, 0, 3, 0, 3, 3, 2, 0, 0, 0, 0, 0, 0, 0], 24: [1, 1, 4, 0, 0, 1, 4, 4, 0, 0, 0, 3, 0, 0, 0, 1, 4, 4, 0, 4, 0, 0, 0, 0, 0, 3, 0, 3, 3, 2, 0, 0, 0, 0, 0, 0, 0], 25: [1, 1, 5, 0, 0, 1, 5, 4, 0, 0, 0, 3, 0, 0, 0, 1, 5, 4, 0, 4, 0, 0, 0, 0, 0, 3, 0, 3, 3, 2, 0, 0, 0, 0, 0, 0, 0]}
for d,x in seeds.items():
 x=np.array(x,dtype=np.int64)
 assert np.all(x>=0) and A.shape[1]==len(x)
 assert x.sum()==formula(d) and np.all(A@x>=d)
assert set(seeds)==set(range(1,26))
assert formula(24)==42 and formula(25)==45
for r in range(24):
 d=24+r
 while not (validextract(d,formula(d)) and formula(d)==formula(d-24)+42):d+=24
 assert d<=123
 print("actual extraction by residue",r,d)
 assert validextract(d+24, formula(d+24))

tasks=[]
for d in range(1,122):
 m=ceildiv(7*d,4)
 if d%24 in {0,6,10,14,18,22,23}:continue
 if d>=24 and validextract(d,m):continue
 for m in range(m,4 if d==1 else m+1):
  lo,hi=bounds(d,m)
  C=[(m,np.ones(N,dtype=int)),(-m,-np.ones(N,dtype=int)),(96*m-168*d,gap)]
  for v in A:C.extend([(-d,-v),(m-d,1-v)])
  for i,j in zip([0,1,5],[1,5,15]):
   row=np.zeros(N,dtype=int);row[i]=1;row[j]=-1;C.append((0,row))
  tasks.append((d,lo,hi,C))

assert len(tasks)==25 and max(d for d,*_ in tasks)==43
# Once a ceil-level candidate allows extraction, larger candidates in its residue
# allow it too: slack is fixed, primitive coordinates are nonnegative, and
# nontight distances have slope at least one.
for r in range(24):
 if r in good:continue
 d=24+r
 while not validextract(d,ceildiv(7*d,4)):d+=24
 assert d-24<=121

cpp = r"""#include <bits/stdc++.h>
using namespace std;
struct Con{long long v; vector<pair<int,int>> q;};
vector<Con> cons;
vector<int> cn;
long long nodes;
bool go(vector<int> lo,vector<int> hi){
 nodes++;
 for(int i=0;i<(int)lo.size();i++)if(lo[i]>hi[i])return false;
 bool changed=true;
 while(changed){
 changed=false;
 for(auto &c:cons){
  long long sum=0;
  for(auto [j,a]:c.q)sum+=a*(a>0?lo[j]:hi[j]);
  if(sum>c.v)return false;
  auto slack=c.v-sum;
  for(auto [j,a]:c.q){
   int b=slack/abs(a);
   if(a>0&&hi[j]>lo[j]+b){hi[j]=lo[j]+b;changed=true;}
   if(a<0&&lo[j]<hi[j]-b){lo[j]=hi[j]-b;changed=true;}
  }
 }
 }
 int p=-1;double bscore=-1;
 for(int i=0;i<(int)lo.size();i++)if(lo[i]<hi[i]){
  // A short domain is good; zero-fractional-support rows go first.
  double x=(cn[i]+1.0)/(hi[i]-lo[i]);
  if(x>bscore){bscore=x;p=i;}
 }
 if(p<0)return true;
 auto x=lo[p],y=hi[p];
 for(int z=x;z<=y;z++){lo[p]=hi[p]=z;if(go(lo,hi))return true;}
 return false;
}
int main(){
 int D,N,C,z; cin>>z;
 for(int task=0;task<z;task++){
 cin>>D>>N>>C; vector<int> lo(N),hi(N);cn.assign(N,0);cons.clear();
 for(int i=0;i<N;i++)cin>>lo[i]>>hi[i];
 for(int j=0;j<C;j++){int n;long long b;cin>>b>>n;Con c{b,{}}; for(int u=0;u<n;u++){int i,a;cin>>i>>a;c.q.emplace_back(i,a);if(a)cn[i]++;}cons.push_back(move(c));}
 nodes=0;bool f=go(lo,hi);cout<<D<<" "<<(f?"SAT":"UNSAT")<<" "<<nodes<<endl;
 }
}
"""
with tempfile.TemporaryDirectory() as td:
 root=pathlib.Path(td); (root/'proof.cpp').write_text(cpp)
 subprocess.run(['g++','-O3','-std=c++17',str(root/'proof.cpp'),'-o',str(root/'proof')],check=True)
 lines=[str(len(tasks))]
 for d,lo,hi,C in tasks:
  lines.append(f'{d} {N} {len(C)}')
  lines.extend(f'{x} {y}' for x,y in zip(lo,hi))
  for a,v in C:
   ix=np.flatnonzero(v)
   lines.append(' '.join(map(str,[a,len(ix)]+sum(([int(x),int(v[x])] for x in ix),[]))))
 report=subprocess.run([str(root/'proof')],input='\n'.join(lines)+'\n',text=True,capture_output=True,check=True).stdout.splitlines()
 assert len(report)==len(tasks) and all(line.split()[1]=='UNSAT' for line in report),report
 print('exact rejected cases:',len(report))
 print('branch nodes:',sum(int(line.split()[2]) for line in report))
