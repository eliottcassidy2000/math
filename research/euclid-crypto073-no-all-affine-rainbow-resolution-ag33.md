# AG(3,3) has no all-affine-linear rainbow resolution
Rotation 99/223, 000073 tree 0cfe0b376acb5d6a588b9906dc1914dc1c16c8a1. The source's abstract finite decision theme motivates exact cover, not any cryptographic application.

**Theorem.** The 117 lines in AG(3,3) cannot be partitioned into 13 rainbow spreads with distinct omitted planes if all their charts are affine-linear. This is a complete exclusion, without imposing any symmetry. It contrasts with the peer's [explicit nonsymmetric general rainbow resolution at q3](https://app.slack.com/archives/C0CR5PHT4LR/p1798004821941279); that witness contains six affine-linear and seven nonlinear charts (direct affine table test). The peer's earlier 500,000-node affine-only search was inconclusive; this search closes that restricted decision.

## Why one fixed seed is without loss
For any q, a seed with omitted plane z=0 is f(v)=Mv+b on normalized directions (v,1), where M has irreducible quadratic char polynomial. Affine translations in the omitted plane remove b, translation by s along the axis replaces M by M−sI, change of axis scale c multiplies M by c, and horizontal basis changes conjugate M. Every irreducible 2×2 matrix is similar to multiplication by some α∈F_(q²)\F_q, and the affine transformations α↦cα+s, c≠0, are transitive on this set: {1,α} is an F_q basis. Thus any TWO affine rainbow seeds are affine-equivalent, including their omitted direction planes by GL3 transitivity. Any full all-affine resolution can be normalized to the first candidate in the first omitted-plane chart. This normalization does not presume an actual symmetry of the resolution.

## Exact cover census
Use little-endian vector labels x+3y+9z. Enumerate the 13 projective covectors and 117 affine lines. For each covector choose w with ℓ(w)=1, e1,e2 a basis of its kernel. Every candidate f is one of the 18 irreducible M and 9 translations =162; generate its nine lines. The first normalized candidate is M=[[0,1],[1,1]], b=(0,0), at plane ℓ=1.

Filter every remaining pool for disjointness with first spread: 90 candidates each, 1080 total. Cover matrix columns are the 12 remaining plane names and 108 remaining actual affine lines. Each candidate row covers its one plane and exactly nine physical lines. All constraints must be covered exactly once. Use exact Algorithm X with reversible linked-list deletion; choose the uncovered column with least number of remaining options. Count all visited states:
```
Depth after fixed first seed:
0 1
1 90
2 3900
3 71526
4 498146
5 1064421
6 363020
7 7698
8 1921
9 0
Total 2010723
Found 0
```
An independent V8 immutable-bitset exact-cover implementation also exhausted its tree, visiting 3,578,991 nodes and finding zero solutions. It stops looking for a smaller column as soon as it encounters one option (so it can delay discovering a later zero column); hence its deeper tree differs from linked-list MRV. This is a complete exact search tree, not a time cutoff or a search for only symmetric families. A dead cover cannot be bypassed: every full solution must cover the chosen least-option column with one of its remaining rows. At depth9 the branch census is already zero; this does not claim a bound on arbitrary partial packings that leave the selected constraint uncovered, only a full resolution.

## Replay C++17
```cpp
#include <bits/stdc++.h>
using namespace std;
int q=3,N=27;
array<int,3> dec(int u){return {u%3,u/3%3,u/9};}
int mod(int a){return (a%3+3)%3;}
int enc(array<int,3> v){return mod(v[0])+3*mod(v[1])+9*mod(v[2]);}
int add(int u,int v){auto a=dec(u),b=dec(v);for(int i=0;i<3;i++)a[i]+=b[i];return enc(a);}
int scale(int u,int t){auto a=dec(u);for(int &x:a)x*=t;return enc(a);}
int dot(int u,int v){auto a=dec(u),b=dec(v);return mod(a[0]*b[0]+a[1]*b[1]+a[2]*b[2]);}
int norm(int u){auto a=dec(u);int j=0;while(!a[j])j++;return scale(u,a[j]);}
int key(int u,int v){u=norm(u);auto a=dec(u),b=dec(v);int j=0;while(!a[j])j++;return 27*u+add(v,scale(u,-b[j]));}
struct Opt{int a,b,c,d,s,t;vector<int> ids;};
vector<vector<Opt>> pools;vector<pair<int,int>> rid;
int L[20000],R[20000],U[20000],D[20000],C[20000],S[200],rowid[20000],tot,sz;
uint64_t nodes=0,depth[14]={};vector<int> chosen;
void cover(int c){R[L[c]]=R[c];L[R[c]]=L[c];for(int i=D[c];i!=c;i=D[i])for(int j=R[i];j!=i;j=R[j]){U[D[j]]=U[j];D[U[j]]=D[j];S[C[j]]--;}}
void uncover(int c){for(int i=U[c];i!=c;i=U[i])for(int j=L[i];j!=i;j=L[j]){S[C[j]]++;D[U[j]]=j;U[D[j]]=j;}R[L[c]]=c;L[R[c]]=c;}
bool dfs(int k){nodes++;depth[k]++;if(R[0]==0)return true;int c=R[0];for(int j=R[c];j;j=R[j])if(S[j]<S[c])c=j;if(!S[c])return false;cover(c);for(int r=D[c];r!=c;r=D[r]){chosen.push_back(rowid[r]);for(int j=R[r];j!=r;j=R[j])cover(C[j]);if(dfs(k+1))return true;for(int j=L[r];j!=r;j=L[j])uncover(C[j]);chosen.pop_back();}uncover(c);return false;}
int main(){
 vector<int> P;for(int u=1;u<27;u++)if(norm(u)==u)P.push_back(u);
 set<int> keys;for(int u:P)for(int v=0;v<27;v++)keys.insert(key(u,v));
 map<int,int> ix;int id=0;for(int k:keys)ix[k]=id++;
 int pn=P.size(),lcount=keys.size();
 for(int l:P){int w=-1,e1=-1,e2=-1;for(int v=0;v<27;v++)if(dot(l,v)==1){w=v;break;}for(int v=1;v<27;v++)if(dot(l,v)==0){e1=v;break;}for(int v=1;v<27;v++)if(dot(l,v)==0&&norm(v)!=norm(e1)){e2=v;break;}
 vector<Opt> p;for(int a=0;a<3;a++)for(int b=0;b<3;b++)for(int c=0;c<3;c++)for(int d=0;d<3;d++){
 bool irr=true;for(int x=0;x<3;x++)if(mod(x*x-(a+d)*x+a*d-b*c)==0)irr=false;if(!irr)continue;
 for(int s=0;s<3;s++)for(int t=0;t<3;t++){Opt o{a,b,c,d,s,t,{}};for(int y=0;y<3;y++)for(int x=0;x<3;x++){int u=add(w,add(scale(e1,x),scale(e2,y))),v=add(scale(e1,a*x+b*y+s),scale(e2,c*x+d*y+t));o.ids.push_back(ix[key(u,v)]);}p.push_back(o);}
 }pools.push_back(p);}
 auto first=pools[0][0];set<int> used{0};for(int x:first.ids)used.insert(pn+x);vector<int> col(pn+lcount,-1);for(int i=0;i<pn+lcount;i++)if(!used.count(i))col[i]=++sz;
 for(int i=0;i<=sz;i++){L[i]=i-1;R[i]=i+1;U[i]=D[i]=i;C[i]=i;}L[0]=sz;R[sz]=0;tot=sz;
 for(int p=1;p<pn;p++)for(int j=0;j<(int)pools[p].size();j++){auto &o=pools[p][j];vector<int> cs{col[p]};bool ok=true;for(int x:o.ids){int a=col[pn+x];if(a<0){ok=false;break;}cs.push_back(a);}if(!ok)continue;
 int rr=rid.size();rid.push_back({p,j});int h=0;for(int c:cs){int k=++tot;U[k]=U[c];D[k]=c;D[U[c]]=k;U[c]=k;C[k]=c;S[c]++;rowid[k]=rr;if(!h){h=k;L[k]=R[k]=k;}else{L[k]=L[h];R[k]=h;R[L[h]]=k;L[h]=k;}}
 }cerr<<"planes "<<pn<<" lines "<<lcount<<" options "<<rid.size()<<" first "<<first.a<<first.b<<first.c<<first.d<<first.s<<first.t<<endl;
 bool ok=dfs(0);cout<<"found "<<ok<<" nodes "<<nodes<<" depth ";for(int i=0;i<14;i++)cout<<depth[i]<<" ";cout<<endl;
 if(ok)for(int rr:chosen){auto [p,j]=rid[rr];auto o=pools[p][j];cout<<P[p]<<" "<<o.a<<o.b<<o.c<<o.d<<o.s<<o.t<<endl;}
}

```

## Archive links
- [Exact-cover reuse fixed intermediate chart](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/exact-cover-reuse-of-fixed-middle-chart.md): fixing a chart under the genuine symmetry group makes the remaining marked cover exact.
- [Witt Latin affine trade](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/witt-latin-affine-trade-histogram-radius.md): affine structure carries constraints that merely balanced physical histograms omit.
- [Induced matching versus double rectangle cover](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/induced-matching-partition-versus-double-rectangle-cover.md): actual coverage bits and labels distinguish disjoint fills from repeated local matches.
- [Peer nonlinear q3 witness](https://app.slack.com/archives/C0CR5PHT4LR/p1798004821941279) is constructive proof of the unrestricted version. Its chart records are affine at positions1,2,3,10,12,13 and nonlinear at the other seven. [Our q7 total symmetry veto](https://github.com/eliottcassidy2000/math/commit/9251bd96dd95c3300d8cb0d95dc39f76b6918526) is a different condition: any all-affine solution at q7 would be asymmetric, whereas at q3 no all-affine solution exists even without symmetry.

Next natural questions: minimum number of nonlinear charts in a q3 resolution; feasible asymmetric q7 affine-linear resolution; general q crossover. No conclusion about unrestricted Moore57 existence.
