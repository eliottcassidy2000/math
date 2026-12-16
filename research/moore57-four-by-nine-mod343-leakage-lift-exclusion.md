# Moore-57: the four-by-nine marked component fails the mod-343 leakage lift

This excludes a diameter-four bipartite mixed component of shore sizes **4 and 9** with a distance-four pair on the four-vertex shore and two universal vertices on that shore, in the balanced marking of a hypothetical Moore(57,2). It treats both zero and nonzero second carry. It extends the [4-by-3,5,7 exclusions](https://github.com/eliottcassidy2000/math/blob/39265a1f19785dcbf134b04a4ce88691aa7af1ac/research/fermat-moore57-four-shore-odd-carry-sylvester-veto.md), and covers the branches not covered by the [mixed-mask 4-by-9 argument](https://github.com/eliottcassidy2000/math/blob/eceac77fdb70264856d0fd4879eef350071a0d88/research/moore57-four-by-nine-nonzero-carry-mixed-masks-excluded.md). It is a conditional marked-support exclusion, not a nonexistence proof for the graph.

## Shared leakage and the missing digit

Use the clean sign matrices S,T and the scaled compression C=7A_H on the component H. The mixed modulo-seven rectangle X obeys X+SX+XT=0. On the smaller shore put the distance-four pair first. Their row supports are nonempty and disjoint. The remaining two rows are all mixed. The first two rows' mixed representatives are odd. In the zero-carry branch the bottom rows are odd nonzero representatives; in the nonzero branch they are even representatives, with zero allowed.

The actual integral scaled leakage K=49G_H is symmetric, with its diagonal fixed by the mixed edge squares. It is block diagonal across the two shores and its first named off-diagonal is zero. It commutes with C. These were the earlier linear checks. There is an additional restriction before solving them freely: since every edge from H to the complement is clean, all outside entries in the normalized compression A are integers. From G=56I−A−A²,

    K ≡ 56·49 I − 7C − C²  (mod 49).

Thus if K₀ is formed with the fixed diagonal, forced zero entries, and representatives of those residues at the free entries, it is necessary that

    [C,Z] ≡ −[C,K₀]/49 (mod 7),  where K=K₀+49Z.

Here Z has exactly the same allowable off-diagonal positions and zero diagonal. The right-hand side is integral because K₀ is congruent to a polynomial in C. This is a mod-343 commutator check, not a rerun of a freely chosen Gram mod 7. It transfers the [first-failed-digit idea in the shtuka comparison](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/residue-tree-precision/analytic-base-change-first-failed-jet.md): put both conditions on the same lift before reducing another digit.

## Exact census

Switch either shore independently so its first row is all plus off-diagonal. On the small shore keep all eight normalized masks. On the large shore the remaining eight labels are just an unsigned graph recording their signs. Use one representative of each of the 12,346 graphs in [McKay's graph8 table](https://users.cecs.anu.edu.au/~bdm/data/graphs.html); all mixed rectangle columns remain freely enumerated on that representative, so no assumption about where the two row supports sit is made. Take the unrestricted Sylvester kernel over F₇, row-reduce its parameter basis on the first two rows, and enumerate those projections before the remaining free parameters. Expand each mixed value in the parity specified by the branch. Fill every unmarked cross entry with ±7 and keep the one-route condition at the distance-four pair. The inexpensive checks [S,K_small]=0 and [YYᵀ,K_small]=0 are necessary because the same symmetric K commutes with C, where Y is the full cross block.

| Carry | Sylvester and support | Small-shore commutator | Clean fills passing pair route | Small Gram and cross product | Full mod-101 Gram | Mod-343 lift |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Zero | 1428 | 1372 | 31800 | 2376 | 240 | 0 |
| Nonzero | 3768 | 3304 | 108696 | 2376 | 240 | 0 |

All 480 candidates reaching the last check already have feasible fixed-position residues modulo 49. Every last system is inconsistent after division by 49 and reduction modulo seven. Positivity or rank assumptions on the leakage Gram are not used.

## Exact replay

Save the blocks as gram.cpp and jet.py. Download [graph8.g6](https://users.cecs.anu.edu.au/~bdm/data/graph8.g6) (SHA-256 `546a249902101c97d3aa590f93e53366854bd0a6f405aa59bdb32d25c57f845a`).

```sh
g++ -O3 -std=c++17 gram.cpp -o gram
./gram < graph8.g6 > moore9.out
python3 jet.py
```

```cpp
#include<bits/stdc++.h>
using namespace std;
const int Q=7;int md(int v){v%=Q;return v<0?v+Q:v;} int IV[]={0,1,4,5,2,3,6};
using V=vector<int>;using M=vector<V>;
M ker(M A,int d){
 int q=0,n=A.size();V pv;for(int h=0;h<d;h++){
  int w=q;while(w<n&&!A[w][h])w++;if(w==n)continue;
  swap(A[w],A[q]);auto &R=A[q];
  int f=IV[R[h]];for(int k=h;k<d;k++)R[k]=R[k]*f%Q;
  for(int i=0;i<n;i++)if(i!=q&&A[i][h]){
   int g=Q-A[i][h]; for(int j=h;j<d;j++)A[i][j]=(A[i][j]+g*R[j])%Q;
  }pv.push_back(h);q++;
 }M b;
 for(int h=0,w=0;h<d;h++){if(w<q&&h==pv[w]){w++;continue;}V v(d);v[h]=1;for(int i=0;i<q;i++)v[pv[i]]=md(-A[i][h]);b.push_back(v);}
 return b;
}
int mdim(M A,int d){return d-ker(move(A),d).size();}

const int Pm=101; int PI[Pm];
int red(int x){x%=Pm;return x<0?x+Pm:x;}
bool sys(M A,int nv){
 int q=0,n=A.size();for(int h=0;h<nv;h++){
  int w=q;while(w<n&&!A[w][h])w++;if(w==n)continue;
  swap(A[w],A[q]);V &R=A[q];int f=PI[R[h]];for(int k=h;k<=nv;k++)R[k]=R[k]*f%Pm;
  for(int i=q+1;i<n;i++)if(A[i][h]){int g=Pm-A[i][h];for(int k=h;k<=nv;k++)A[i][k]=(A[i][k]+g*R[k])%Pm;}
  q++;
 }for(int i=q;i<n;i++)if(A[i][nv])return false;return true;
}
void makeeq(M &out,const M &C,const V &diag,const vector<pair<int,int>>& pos){
 int n=diag.size();for(int i=0;i<n;i++)for(int j=i+1;j<n;j++){
  V w;for(auto [x,y]:pos)w.push_back(red((j==x?C[i][y]:0)+(j==y?C[i][x]:0)-(i==x?C[y][j]:0)-(i==y?C[x][j]:0)));
  w.push_back(red(C[i][j]*(diag[i]-diag[j])));
  if(any_of(w.begin(),w.end(),[](int x){return x!=0;}))out.push_back(move(w));
 }
}
const vector<pair<int,int>> SP={{0,2},{0,3},{1,2},{1,3},{2,3}};
long long stats[2][5]={};
void gram(const M &S,const M &T,V &v,bool carry,const string &g,int id){
 const int b=T.size(),n=4+b;
 M Y(4,V(b)),C(n,V(n));V P(4),D(n);vector<pair<int,int>> holes, GP=SP;
 for(int i=0;i<4;i++)for(int j=0;j<4;j++)C[i][j]=7*S[i][j];
 for(int i=0;i<b;i++)for(int j=0;j<b;j++)C[i+4][j+4]=7*T[i][j];
 for(int i=0;i<b;i++)for(int j=i+1;j<b;j++)GP.push_back({i+4,j+4});
 for(int i=0;i<4;i++)for(int j=0;j<b;j++){
  int x=v[i*b+j];if(i<2&&!x){holes.push_back({i,j});continue;}
  if((x&1)!=(!carry||i<2))x-=7;
  Y[i][j]=x;D[i]+=49-x*x;D[j+4]+=49-x*x;
 }
 for(int i=0;i<4;i++)P[i]=D[i];
 M intrinsic;makeeq(intrinsic,S,P,SP);stats[carry][0]++;
 if(!sys(intrinsic,5))return;stats[carry][1]++;
 for(int mask=0;mask<1<<(int)holes.size();mask++){
  int route=0;for(int k=0;k<(int)holes.size();k++){
   auto [i,j]=holes[k];int z=(mask>>k&1)?7:-7;Y[i][j]=z;
   route+=(i==0? v[b+j]:v[j])*(z/7);
  }if(md(route))continue;stats[carry][2]++;
  M A(4,V(4));for(int i=0;i<4;i++)for(int j=0;j<4;j++)for(int k=0;k<b;k++)A[i][j]+=Y[i][k]*Y[j][k];
  M w=intrinsic;makeeq(w,A,P,SP);if(!sys(w,5))continue;stats[carry][3]++;
  for(int i=0;i<4;i++)for(int j=0;j<b;j++)C[i][j+4]=C[j+4][i]=Y[i][j];
  M F;makeeq(F,C,D,GP);if(!sys(F,GP.size()))continue;stats[carry][4]++;
  cout<<"OPEN "<<g<<" "<<id<<" "<<carry<<" "<<mask;for(int x:v)cout<<" "<<x;cout<<"\n";
 }
}

int main(int argc,char**argv){
 for(int i=1;i<Pm;i++)for(int j=1;j<Pm;j++)if(i*j%Pm==1)PI[i]=j;
 const int b=9,n=4*b; int G=0; string g;
 long long hist[8][37][19]={},cases[8][2][10][10]={};
 while(cin>>g){assert(g[0]=='G'&&g.size()==6);M T(b,V(b));for(int i=1;i<b;i++)T[0][i]=T[i][0]=1;
 for(int j=2,bit=0;j<b;j++)for(int i=1;i<j;i++,bit++)T[i][j]=T[j][i]=((g[1+bit/6]-63)>>(5-bit%6)&1)?1:-1;
 for(int id=0;id<8;id++){
  M S(4,V(4));for(int i=1;i<4;i++)S[0][i]=S[i][0]=1;
  for(int j=2,m=0;j<4;j++)for(int i=1;i<j;i++,m++)S[i][j]=S[j][i]=(id>>m&1)?1:-1;
  M F(n,V(n));for(int i=0;i<4;i++)for(int j=0;j<b;j++){
    V &r=F[i*b+j];r[i*b+j]=1;
    for(int k=0;k<4;k++)if(k!=i)r[k*b+j]=md(S[i][k]);
    for(int k=0;k<b;k++)if(k!=j)r[i*b+k]=md(T[k][j]);
  }
  M B=ker(F,n),P=B;for(auto &v:P)v.resize(2*b);int r=mdim(P,2*b);
  hist[id][B.size()][r]++;

  if(r<1)continue;
  // Row-reduce the parameter basis on the first two rows only.
  int q=0;for(int h=0;h<2*b;h++){
   int w=q;while(w<(int)B.size()&&!B[w][h])w++;if(w==(int)B.size())continue;
   swap(B[q],B[w]);auto &v=B[q];int f=IV[v[h]];for(int &z:v)z=z*f%7;
   for(int k=0;k<(int)B.size();k++)if(k!=q&&B[k][h]){int f=7-B[k][h];for(int j=0;j<n;j++)B[k][j]=(B[k][j]+f*v[j])%7;}
   q++;
  }
  assert(q==r);V cur(n);
  auto step=[&](int d){for(int i=0;i<n;i++){int z=cur[i]+B[d][i];cur[i]=z>=7?z-7:z;}};
  function<void(int)> top=[&](int d){
   if(d<r){for(int z=0;z<7;z++){top(d+1);step(d);}return;}
   int m=0,l=0;for(int j=0;j<b;j++){if(cur[j]&&cur[b+j])return;m+=cur[j]!=0;l+=cur[b+j]!=0;}
   if(!m||!l)return;
   // First-stage residues allow both lift parities for all bottom entries except zeros.
   function<void(int)> bot=[&](int u){
    if(u<(int)B.size()){for(int z=0;z<7;z++){bot(u+1);step(u);}return;}
    bool nz=true;for(int i=2*b;i<n;i++)nz &= cur[i]!=0;
    cases[id][1][min(m,l)][max(m,l)]++;
    gram(S,T,cur,true,g,id); if(nz){cases[id][0][min(m,l)][max(m,l)]++;gram(S,T,cur,false,g,id);}
   };bot(r);
  };top(0);

 }
 G++;
 }
 cerr<<"graphs "<<G<<"\n";for(int c=0;c<2;c++){cerr<<c;for(auto k:stats[c])cerr<<" "<<k;cerr<<"\n";}for(int id=0;id<8;id++)for(int c=0;c<2;c++)for(int k=1;k<=b;k++)for(int l=k;k+l<=b;l++)if(cases[id][c][k][l])cout<<id<<" "<<c<<" "<<k<<" "<<l<<" "<<cases[id][c][k][l]<<"\n";
}

```

```python
import itertools
def matrices(row):
 _,g,ids,carry,mask,*v=row.split(); sid,carry,mask=map(int,(ids,carry,mask));v=list(map(int,v))
 C=[[0]*13 for _ in range(13)]
 for j in range(1,4):C[0][j]=C[j][0]=7
 for k,(i,j) in enumerate([(1,2),(1,3),(2,3)]):C[i][j]=C[j][i]=7 if sid>>k&1 else -7
 for j in range(5,13):C[4][j]=C[j][4]=7
 for k,(i,j) in enumerate((i,j) for j in range(6,13) for i in range(5,j)):C[i][j]=C[j][i]=7 if (ord(g[1+k//6])-63)>>(5-k%6)&1 else -7
 D=[0]*13;h=0
 for i in range(4):
  for j in range(9):
   a=v[i*9+j]
   if i<2 and not a:
    a=7 if mask>>h&1 else -7;h+=1
   else:
    if (a%2)!=int(not carry or i<2):a-=7
    D[i]+=49-a*a;D[j+4]+=49-a*a
   C[i][j+4]=C[j+4][i]=a
 P=[(i,j) for i in range(13) for j in range(i+1,13) if (i<4)==(j<4) and (i,j)!=(0,1)]
 return C,D,P
def lift(C,D,P,n):
 K=[[0]*13 for _ in range(13)]
 for i in range(13):
  for j in range(i,13):
   k=56*49*(i==j)-7*C[i][j]-sum(a*b for a,b in zip(C[i],C[j]))
   if i==j:
    if (k-D[i])%n:return None
    K[i][j]=D[i]
   elif (i,j) in P:K[i][j]=K[j][i]=k%n
   elif k%n:return None
 A=[]
 for i in range(13):
  for j in range(i+1,13):
   r=[(C[i][v] if j==u else 0)+(C[i][u] if j==v else 0)-(C[v][j] if i==u else 0)-(C[u][j] if i==v else 0) for u,v in P]
   w=sum(C[i][h]*K[h][j]-K[i][h]*C[h][j] for h in range(13));assert not w%n
   A.append(r+[-w//n])
 return A
def ok(A,p):
 if A is None:return False
 A=[[x%p for x in a] for a in A];q=0
 for j in range(len(A[0])-1):
  k=next((k for k in range(q,len(A)) if A[k][j]),None)
  if k is None:continue
  A[q],A[k]=A[k],A[q];v=A[q]; f=pow(v[j],-1,p)
  for k in range(q+1,len(A)):
   r=A[k];g=f*r[j]
   if g:r[j:]=[(a-g*b)%p for a,b in zip(r[j:],v[j:])]
  q+=1
 return all(not a[-1] for a in A[q:])
counts=[0,0]
for s in open('moore9.out'):
 if not s.startswith('OPEN '):continue
 C,D,P=matrices(s);A=lift(C,D,P,49)
 assert A is not None and not ok(A,7)
 counts[int(s.split()[3])]+=1
assert counts==[240,240]
print('modulo 343 rejects all 480 modulus-101 survivors')

```
