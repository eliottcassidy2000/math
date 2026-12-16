# Four static Gram entries suffice to exclude the Moore-57 four-by-nine component

**Conditional support exclusion, not a nonexistence proof for Moore-57.** The [mod-343 leakage lift](https://github.com/eliottcassidy2000/math/blob/03f6d4733cf9854f488974664e2c05e052ef4873/research/moore57-four-by-nine-mod343-leakage-lift-exclusion.md) ruled out both carry branches of the named four-by-nine component. The same lift has a short projection with **no unknown leakage entries**. It rejects every clean completion after the Sylvester and disjoint-pair route checks. A fixed bank of just **four scalar congruences mod 49** on the four-vertex shore does it for both branches. Two suffice on the zero-carry branch.

## Eliminate the exterior Gram before choosing any free entry

Write the normalized interior block as C/7, with
```
C = [ 7S  Y  ]
    [ Yᵀ  7T ].
```
The matrix B of normalized entries from the component to the exterior is integral: those edges are all clean. Put W=B Bᵀ. The actual scaled leakage satisfies
`K=49G_H=49·56I−7C−C²−49W.`
As in the original proof, K commutes with C and is zero across the two shores. Therefore W commutes with C and its cross block is fixed exactly:
`W_cross=−(Y+SY+YT)/7.`
Use that *same* block in the diagonal part of the commutator. The two exact consequences are
```
49[S,W_left]  + [S,YYᵀ] = 0
49[T,W_right] + [T,YᵀY] = 0.
```
For example the left equation is obtained by multiplying 7[S,W_left]+Y W_crossᵀ−W_cross Yᵀ=0 by seven. The Y and YTYᵀ terms cancel. Consequently both displayed ordinary Gram commutators vanish mod 49. The four-entry proof uses only the **first** one. This is the diagonal projection of the previously required mod-343 equations, not a new choice of free Gram mod 49.

There is also an independent exterior-parity screen. For sign rows of length m, let b_i be the parity of the number of minus signs in row i. Then W_ij≡m−2(b_i+b_j) mod 4; the cross rectangle has zero two-by-two additive differences modulo 4. For 4×9, m=44. This rejects every zero-carry fill and all but 56 nonzero-carry fills after the route check. The mod-49 bank does not require this parity screen.

## Counts and sharpness in the static named model

| Branch | Rectangles after mixed support | Clean fills after the disjoint-pair route | Left Gram mod-49 passes | Minimum fixed bank |
|---|---:|---:|---:|---:|
| Zero carry | 1,428 | 35,496 | 0 | 2 |
| Nonzero carry | 3,768 | 153,384 | 0 | 4 |

The order of the six possible reads is (01,02,03,12,13,23). For example 01,02,03,12 reject all fills in both branches. The enumeration records where each candidate fails, then checks every subset of the six reads. There are eight common four-entry banks. No three-entry bank suffices on this **specified relaxed candidate collection**; this is not a lower bound for arbitrary Moore-graph proof methods. One can also use the right-shore mod-49 commutator by itself, but it is larger.

As in the [Collatz shared-register test](https://github.com/eliottcassidy2000/math/blob/e46ac398dd758ac111d1d4447259359d557f269b/research/heraclitus_collatz_third_join_exclusion_75_shared_branch_bank.md), the comparison is useful because both equations refer to the same witness. Here the exact shared exterior block can be eliminated altogether before testing the remaining residue. It is also a small hitting-bank analogue of the [Erdős #600 footprint bank](https://github.com/eliottcassidy2000/math/blob/8519a20d35b87ab3c6f35b532dd5173193842a5d/research/erdos600-bounded-omission-sharp-footprint-bank.md): preserve the full rejection set, not just a total count.

## Standalone exact replay

The first block generates all 12,346 unlabeled eight-vertex graphs (one normalized sign representative on the nine-vertex shore). It adds a new vertex with every neighborhood, then deduplicates by individualization/refinement canonical code. Refinement is invariant under isomorphism; a skipped twin is interchangeable by a transposition preserving every current cell. This reproduces the earlier candidate counts without downloading graph data. The second block checks only the Sylvester kernel, the pair route, and the four-shore Gram records. Compile both with C++17 and run `./gen | ./check`.

```cpp

#include<bits/stdc++.h>
using namespace std;
int A[9],n;
using V=vector<int>;using P=vector<V>;
void refine(P&p){
 for(;;){P r;for(auto &B:p){
  map<V,V> Q;
  for(int x:B){V c;for(auto &C:p){int z=0;for(int y:C)z+=(A[x]>>y)&1;c.push_back(z);}Q[c].push_back(x);}
  for(auto &[c,I]:Q)r.push_back(I);
 }if(r.size()==p.size())return;p=move(r);}
}
uint32_t can(P p){
 refine(p);int k=-1;for(int i=0;i<int(p.size());i++)if(p[i].size()>1&&(k<0||p[i].size()<p[k].size()))k=i;
 if(k<0){uint32_t a=0;int t=0;for(int j=1;j<n;j++)for(int i=0;i<j;i++,t++)if(A[p[i][0]]>>p[j][0]&1)a|=1u<<t;return a;}
 uint32_t a=UINT32_MAX;V tried;
 for(int x:p[k]){bool twin=false;for(int y:tried)if(!((A[x]^A[y])&~((1<<x)|(1<<y)))){twin=true;break;}if(twin)continue;tried.push_back(x);
  P q=p;V Q;for(int y:p[k])if(y!=x)Q.push_back(y);q[k]=V{x};q.insert(q.begin()+k+1,Q);
  a=min(a,can(q));
 }
 return a;
}
int main(){
 vector<uint32_t> S{0};vector<int> W{0,1,2,4,11,34,156,1044,12346};
 for(n=2;n<=8;n++){
  unordered_set<uint32_t> T;
  for(auto v:S){fill(A,A+n,0);int t=0;for(int j=1;j<n-1;j++)for(int i=0;i<j;i++,t++)if(v>>t&1){A[i]|=1<<j;A[j]|=1<<i;}
  for(int q=0;q<1<<(n-1);q++){A[n-1]=q;for(int i=0;i<n-1;i++)A[i]=(A[i]&((1<<(n-1))-1))|((q>>i&1)<<(n-1));
   V all(n);iota(all.begin(),all.end(),0);T.insert(can(P{all}));}
  }
  assert((int)T.size()==W[n]);S.assign(T.begin(),T.end());sort(S.begin(),S.end());cerr<<n<<" "<<S.size()<<"\n";
 }
 for(auto s:S){string g(6,'?');g[0]='G';for(int i=0;i<28;i++)if(s>>i&1)g[1+i/6]+=1<<(5-i%6);cout<<g<<"\n";}
}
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


unsigned long long seen[2][64]={},nshape[2]={};
void gram(const M &S,const M &T,V &v,bool carry,const string &g,int id){
 const int b=T.size();M Y(4,V(b)); vector<pair<int,int>> holes;
 for(int i=0;i<4;i++)for(int j=0;j<b;j++){
  int x=v[i*b+j];if(i<2&&!x){holes.push_back({i,j});continue;}
  if((x&1)!=(!carry||i<2))x-=7;Y[i][j]=x;
 }
 nshape[carry]++;
 for(int mask=0;mask<1<<(int)holes.size();mask++){
  int route=0;for(int k=0;k<(int)holes.size();k++){
   auto [i,j]=holes[k];int z=(mask>>k&1)?7:-7;Y[i][j]=z;route+=(i==0?v[b+j]:v[j])*(z/7);
  }
  if(md(route))continue;
  M L(4,V(4));for(int i=0;i<4;i++)for(int j=0;j<4;j++)for(int k=0;k<b;k++)L[i][j]+=Y[i][k]*Y[j][k];
  int bad=0,bit=0;
  for(int i=0;i<4;i++)for(int j=i+1;j<4;j++,bit++){
   int x=0;for(int k=0;k<4;k++)x+=S[i][k]*L[k][j]-L[i][k]*S[k][j];
   if(x%49)bad|=1<<bit;
  }
  seen[carry][bad]++;
 }
}
int main(int argc,char**argv){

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

 assert(G==12346&&nshape[0]==1428&&nshape[1]==3768);
 const long long totals[]={35496,153384};
 for(int c=0;c<2;c++){long long n=0;for(auto x:seen[c])n+=x;assert(n==totals[c]&&seen[c][0]==0);}
 for(int z=0;z<3;z++){
  int best=7;V hits;for(int m=0;m<64;m++){
   bool ok=true;for(int c=0;c<2;c++)if(z==2||z==c)for(int x=0;x<64;x++)if(seen[c][x]&&!(m&x))ok=false;
   if(!ok)continue;int k=__builtin_popcount((unsigned)m);if(k<best){hits.clear();best=k;}if(k==best)hits.push_back(m);
  }
  if(z==0)assert(hits==V({12,18}));
  if(z==1)assert(hits==V({15,23,27,29,39,43,45,51,53,57}));
  if(z==2)assert(hits==V({15,23,27,29,43,45,51,53}));
  cout<<z<<" minimum="<<best<<" banks=";for(int m:hits)cout<<" "<<m;cout<<"\n";
 }
}

```
