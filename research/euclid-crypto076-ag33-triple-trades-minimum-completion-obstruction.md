# Three-chart trades: local cost change exists, but not at the two-defect minimum
Rotation 102/223, 000076 tree 4a9c59ff98cf9ea048c51189454aae02178ee06a. Source title suggests a purely combinatorial triple-join problem. All work is on physical rainbow spreads at AG(3,3).

Recall the [exact minimum two nonlinear charts](https://github.com/eliottcassidy2000/math/commit/ca41500b6195c578d731e8e0925405a529b5bd4e) and [global pair-trade invariance plus a local five-chart barrier](https://github.com/eliottcassidy2000/math/commit/b3386ac9ab668a857eb48a97246a094d717dd274).
**New results.**
1. Among all disjoint three-chart packs, the only possible cost-changing three-chart trade is exactly 2 nonlinear ↔ 3 nonlinear.
2. NONE of these 2→3 local trades extends to a full resolution whose total nonlinear cost is2. Thus every minimum resolution has no cost-changing trade of ≤3 charts, independent of its chosen representative.
3. Cost3 is nonetheless attained (explicit witness below). Moreover actual full resolutions admit cost-changing three-chart trades away from minimum (explicit 7↔8 witness below). Thus local cost change and actual global extension are different tests, and a separate finite obstruction lives in the all-affine completion.

## Finite normalization and census
Label vectors by x+3y+9z. All rainbow maps in a plane chart form exactly two orbits under affine plane-preserving coordinate changes: 162 affine maps, 486 nonlinear. For affine maps this follows by conjugating an irreducible matrix and scaling/translating its eigenvalue as in the previous theorem. For nonlinear maps the orbit of f=(0,3,6,2,7,4,1,8,5) is exactly486 (enumerate the 23328 transformations), so all are covered. Normalize first named plane to 9 (z=0) and first map to 036471825 (affine) or 036274185 (nonlinear). A plane-preserving transformation has horizontal action A∈GL₂(3), axis scaling λ≠0, shear C∈F3² and translation (T,s); its induced chart is
 v'=(A v+C)/λ, f'(v')=A f(v)+T−s v'.
Retain precisely transformations preserving the chosen first map. They number144 and48 respectively. Their induced action on covectors is the projectivization of the inverse transpose of [[A,C],[0,λ]]. Acting on unordered pairs of the other twelve planes yields the following complete 66-pair orbit representatives:
- affine: (1,3) orbit36; (1,4) orbit18; (1,10) orbit12.
- nonlinear: (1,3) orbit6; (1,10) orbit8; (1,12) orbit24; (10,12) orbit24; (10,19) orbit4.
This is direct enumeration of GL₂(3), λ,C,T,s and orbit sets, not an assumption that an unknown resolution has any symmetry.

In each case precompute all disjoint pairs from the other two planes keyed by their union of 117-bit line masks. For each eligible pair disjoint from the fixed first spread, enumerate each first-plane replacement. If its added lines lie inside the pair's union, find the exact complementary pair in the bank. Keep trades where all THREE charts change (two-chart cases already preserve cost). The resulting exact counts (original disjoint triples, full-3 alternatives, cost changes by direction) are:
```
first type  other planes  triples   full3  2→3  3→2
affine       1,3         62740     144     20    0
affine       1,4         62674     128      4    0
affine       1,10        63744     216     24    0
nonlinear    1,3         62700     230     24   52
nonlinear    1,10        63897     267     18   30
nonlinear    1,12        62887     157     14   14
nonlinear   10,12        63043     128      2    6
nonlinear   10,19        64100     156     12   12
```
These are normalized counts, NOT global labeled counts (different orbit weights). To extend an original 2-nonlinear triple to a minimum full resolution, the other ten named planes must all choose affine charts. All 118 distinct original normalized 2→3 candidates were checked by exact cover restricted to affine completions: **zero** extend; total 52216 search nodes, max507 per candidate. Thus the impossibility at the minimum is global, even though the previous five-chart barrier was proved just for a particular four-state local component.

## Full-resolution witnesses
Plane labels in order: 1,3,4,7,9,10,12,13,16,19,21,22,25. Each string encodes the nine outputs using the usual least kernel basis and normalized w. 
- Cost3 resolution: 036274185 / 174306852 / 138246057 / 615480237 / 507183642 / 527036418 / 831426075 / 372804156 / 462850317 / 705246381 / 480615237 / 804615723 / 258360714. Nonlinear planes 1,10,16.
- Cost7 resolution: 630581472 / 603427518 / 138246057 / 361840725 / 036471825 / 516482037 / 581472630 / 285417630 / 742851360 / 056472831 / 084273165 / 471258603 / 813624705.
- Cost8 resolution: 603175284 / 630725814 / 138246057 / 361840725 / 084713562 / 516482037 / 581472630 / 285417630 / 742851360 / 056472831 / 084273165 / 471258603 / 813624705.
Cost7→8 replaces precisely the charts on planes 1,3,9. All 117 lines are independently checked in both solutions; hence the global three-chart minimum-cost obstruction is not a universal cost conservation law.

## Replays
First compile and run the exact triple census with g++ -O3 -std=c++17. REQ lines list the original normalized 2→3 triple, then replacement strings.
```cpp
#include <bits/stdc++.h>
using namespace std;
using U=__uint128_t;
struct Hash{size_t operator()(U x)const{uint64_t a=x,b=x>>64;a^=b+0x9e3779b97f4a7c15ULL+(a<<6)+(a>>2);return a;}};
int mod(int a){return (a%3+3)%3;}
array<int,3> dec(int u){return {u%3,u/3%3,u/9};}
int enc(array<int,3> v){return mod(v[0])+3*mod(v[1])+9*mod(v[2]);}
int add(int u,int v){auto a=dec(u),b=dec(v);for(int i=0;i<3;i++)a[i]+=b[i];return enc(a);}
int scale(int u,int t){auto a=dec(u);for(int &x:a)x*=t;return enc(a);}
int dot(int u,int v){auto a=dec(u),b=dec(v);return mod(a[0]*b[0]+a[1]*b[1]+a[2]*b[2]);}
int norm(int u){auto a=dec(u);int j=0;while(!a[j])j++;return scale(u,a[j]);}
int key(int u,int v){u=norm(u);auto a=dec(u),b=dec(v);int j=0;while(!a[j])j++;return 27*u+add(v,scale(u,-b[j]));}
struct Map{array<int,9> f;bool affine;}; vector<Map> maps;
int diff2(int a,int b){return mod(a%3-b%3)+3*mod(a/3-b/3);}
int add2(int a,int b){return mod(a%3+b%3)+3*mod(a/3+b/3);}
int scale2(int a,int c){return mod(a%3*c)+3*mod(a/3*c);}
void gen(array<int,9>& f,int k,int mask){if(k==9){int b=f[0],u=diff2(f[1],b),v=diff2(f[3],b);bool aff=true;for(int i=0;i<9;i++)if(f[i]!=add2(b,add2(scale2(u,i%3),scale2(v,i/3))))aff=false;maps.push_back({f,aff});return;}for(int j=0;j<9;j++)if(!(mask>>j&1)){bool ok=true;for(int i=0;i<k;i++){int a=diff2(k,i),b=diff2(j,f[i]);if(mod((a%3)*(b/3)-(a/3)*(b%3))==0){ok=false;break;}}if(ok){f[k]=j;gen(f,k+1,mask|1<<j);}}}
map<int,vector<U>> pools;
int main(){
 array<int,9> f{};gen(f,0,0);
 vector<int> P;for(int u=1;u<27;u++)if(norm(u)==u)P.push_back(u);
 set<int> keys;for(int u:P)for(int v=0;v<27;v++)keys.insert(key(u,v));map<int,int> ix;int id=0;for(int k:keys)ix[k]=id++;
 for(int l:P){int w=-1,e1=-1,e2=-1;for(int v=0;v<27;v++)if(dot(l,v)==1){w=v;break;}for(int v=1;v<27;v++)if(dot(l,v)==0){e1=v;break;}for(int v=1;v<27;v++)if(dot(l,v)==0&&norm(v)!=norm(e1)){e2=v;break;}
 for(auto &o:maps){U m=0;for(int i=0;i<9;i++){int x=i%3,y=i/3,j=o.f[i];int u=add(w,add(scale(e1,x),scale(e2,y))),v=add(scale(e1,j%3),scale(e2,j/3));m|=(U)1<<ix[key(u,v)];}pools[l].push_back(m);}}
 vector<array<int,3>> cases={{0,1,3},{0,1,4},{0,1,10},{1,1,3},{1,1,10},{1,1,12},{1,10,12},{1,10,19}};
 array<int,9> fa={0,3,6,4,7,1,8,2,5},fn={0,3,6,2,7,4,1,8,5};
 for(auto ca:cases){auto [kind,b,c]=ca;auto &A=pools[9],&B=pools[b],&C=pools[c];int i0=0;while(maps[i0].f!=(kind?fn:fa))i0++;U seed=A[i0];
 unordered_map<U,vector<pair<int,int>>,Hash> bank;vector<pair<U,pair<int,int>>> eligible;
 for(int j=0;j<648;j++)for(int k=0;k<648;k++)if(!(B[j]&C[k])){U m=B[j]|C[k];bank[m].push_back({j,k});if(!(m&seed))eligible.push_back({m,{j,k}});}
 uint64_t n=0,change=0,all=0;map<pair<int,int>,uint64_t> hist;map<pair<int,int>,array<int,6>> ex;
 for(int i=0;i<648;i++)if(i!=i0){U need=A[i]&~seed,rem=seed&~A[i];
 for(auto &z:eligible){U m=z.first;if((m&need)!=need)continue;auto it=bank.find((m^need)|rem);if(it==bank.end())continue;auto [j,k]=z.second;for(auto [j2,k2]:it->second){all++;if(j2==j||k2==k)continue;n++;int old=kind+!maps[j].affine+!maps[k].affine,now=!maps[i].affine+!maps[j2].affine+!maps[k2].affine;if(old!=now){change++;hist[{old,now}]++;ex[{old,now}]={i0,j,k,i,j2,k2};if(old==2&&now==3){cout<<"REQ "<<9<<" ";for(int x:maps[i0].f)cout<<x;cout<<" "<<b<<" ";for(int x:maps[j].f)cout<<x;cout<<" "<<c<<" ";for(int x:maps[k].f)cout<<x;cout<<" / ";for(int r:{i,j2,k2}){for(int x:maps[r].f)cout<<x;cout<<" ";}cout<<endl;}}}}
 }
 cout<<"case "<<kind<<" 9 "<<b<<" "<<c<<" triples "<<eligible.size()<<" alternate "<<all<<" full3 "<<n<<" costchange "<<change<<endl;
 for(auto [k,t]:hist){cout<<k.first<<"->"<<k.second<<" count "<<t<<" example ";for(int i:ex[k]){for(int x:maps[i].f)cout<<x;cout<<" ";}cout<<endl;}
 }
}

```
Next compile the affine completion checker. For every distinct REQ prefix, pass six arguments plane label / map string, excluding the replacement part. It prints found0 and exact node count for each.
```cpp
#include <bits/stdc++.h>
using namespace std;
int q=3,N=27;
int mod(int a){return (a%3+3)%3;}
array<int,3> dec(int u){return {u%3,u/3%3,u/9};}
int enc(array<int,3> v){return mod(v[0])+3*mod(v[1])+9*mod(v[2]);}
int add(int u,int v){auto a=dec(u),b=dec(v);for(int i=0;i<3;i++)a[i]+=b[i];return enc(a);}
int scale(int u,int t){auto a=dec(u);for(int &x:a)x*=t;return enc(a);}
int dot(int u,int v){auto a=dec(u),b=dec(v);return mod(a[0]*b[0]+a[1]*b[1]+a[2]*b[2]);}
int norm(int u){auto a=dec(u);int j=0;while(!a[j])j++;return scale(u,a[j]);}
int key(int u,int v){u=norm(u);auto a=dec(u),b=dec(v);int j=0;while(!a[j])j++;return 27*u+add(v,scale(u,-b[j]));}
struct Map{array<int,9> f;bool affine;}; vector<Map> maps;
int diff2(int a,int b){return mod(a%3-b%3)+3*mod(a/3-b/3);}
int add2(int a,int b){return mod(a%3+b%3)+3*mod(a/3+b/3);}
int scale2(int a,int c){return mod(a%3*c)+3*mod(a/3*c);}
void gen(array<int,9>& f,int k,int mask){if(k==9){int b=f[0],u=diff2(f[1],b),v=diff2(f[3],b);bool aff=true;for(int i=0;i<9;i++)if(f[i]!=add2(b,add2(scale2(u,i%3),scale2(v,i/3))))aff=false;maps.push_back({f,aff});return;}
for(int j=0;j<9;j++)if(!(mask>>j&1)){bool ok=true;for(int i=0;i<k;i++){int a=diff2(k,i),b=diff2(j,f[i]);if(mod((a%3)*(b/3)-(a/3)*(b%3))==0){ok=false;break;}}if(ok){f[k]=j;gen(f,k+1,mask|1<<j);}}}
struct Opt{int mi;vector<int> ids;};vector<vector<Opt>> pools;vector<pair<int,int>> rid;vector<int> price;
int L[100000],R[100000],U[100000],D[100000],C[100000],S[200],SA[200],rowid[100000],tot,sz,pn;bool isplane[200];
uint64_t nodes=0,depth[14]={};vector<int> chosen;
void cover(int c){R[L[c]]=R[c];L[R[c]]=L[c];for(int i=D[c];i!=c;i=D[i])for(int j=R[i];j!=i;j=R[j]){U[D[j]]=U[j];D[U[j]]=D[j];S[C[j]]--;if(!price[rowid[j]])SA[C[j]]--;}}
void uncover(int c){for(int i=U[c];i!=c;i=U[i])for(int j=L[i];j!=i;j=L[j]){S[C[j]]++;if(!price[rowid[j]])SA[C[j]]++;D[U[j]]=j;U[D[j]]=j;}R[L[c]]=c;L[R[c]]=c;}
bool dfs(int k,int budget){nodes++;depth[k]++;if(R[0]==0)return true;int c=R[0],minct=INT_MAX,fp=0,fl=0;for(int j=R[0];j;j=R[j]){int v=budget?S[j]:SA[j];if(!v)return false;if(!SA[j]){if(isplane[j])fp++;else fl++;}if(v<minct){minct=v;c=j;}}
 if(fp>budget||fl>9*budget)return false;
 cover(c);for(int r=D[c];r!=c;r=D[r]){int p=price[rowid[r]];if(p>budget)continue;chosen.push_back(rowid[r]);for(int j=R[r];j!=r;j=R[j])cover(C[j]);if(dfs(k+1,budget-p))return true;for(int j=L[r];j!=r;j=L[j])uncover(C[j]);chosen.pop_back();}uncover(c);return false;}
int main(int argc,char**argv){
 int lo=argc>1?atoi(argv[1]):1,hi=argc>2?atoi(argv[2]):6;array<int,9> f{};gen(f,0,0);
 cerr<<"maps "<<maps.size()<<" aff "<<count_if(maps.begin(),maps.end(),[](auto a){return a.affine;})<<endl;
 vector<int> P;for(int u=1;u<27;u++)if(norm(u)==u)P.push_back(u);
 set<int> keys;for(int u:P)for(int v=0;v<27;v++)keys.insert(key(u,v));map<int,int> ix;int id=0;for(int k:keys)ix[k]=id++;
 pn=P.size();int lcount=keys.size();
 for(int l:P){int w=-1,e1=-1,e2=-1;for(int v=0;v<27;v++)if(dot(l,v)==1){w=v;break;}for(int v=1;v<27;v++)if(dot(l,v)==0){e1=v;break;}for(int v=1;v<27;v++)if(dot(l,v)==0&&norm(v)!=norm(e1)){e2=v;break;}
 vector<Opt> p;for(int mi=0;mi<(int)maps.size();mi++){Opt o{mi,{}};for(int i=0;i<9;i++){int x=i%3,y=i/3,j=maps[mi].f[i];int u=add(w,add(scale(e1,x),scale(e2,y))),v=add(scale(e1,j%3),scale(e2,j/3));o.ids.push_back(ix[key(u,v)]);}p.push_back(o);}
 pools.push_back(p);}
 set<int> used;set<int> fixed;
 for(int k=1;k+1<argc;k+=2){
   int l=atoi(argv[k]); int p=find(P.begin(),P.end(),l)-P.begin();
   array<int,9> f{};for(int j=0;j<9;j++)f[j]=argv[k+1][j]-'0';
   int z=0;while(maps[z].f!=f)z++;
   fixed.insert(p);used.insert(p);for(int x:pools[p][z].ids)used.insert(pn+x);
 }
 if(used.size()!=10*fixed.size()){cerr<<"fixed conflict";return 1;}
 vector<int> col(pn+lcount,-1);for(int i=0;i<pn+lcount;i++)if(!used.count(i)){col[i]=++sz;isplane[sz]=i<pn;}
 for(int i=0;i<=sz;i++){L[i]=i-1;R[i]=i+1;U[i]=D[i]=i;C[i]=i;}L[0]=sz;R[sz]=0;tot=sz;
 // insert affine rows before nonaffine rows
 for(int cost=0;cost<=0;cost++)for(int p=0;p<pn;p++)if(!fixed.count(p))for(int j=0;j<(int)pools[p].size();j++){auto &o=pools[p][j];if((!maps[o.mi].affine)!=cost)continue;vector<int> cs{col[p]};bool ok=true;for(int x:o.ids){int a=col[pn+x];if(a<0){ok=false;break;}cs.push_back(a);}if(!ok)continue;
 int rr=rid.size();rid.push_back({p,j});price.push_back(cost);int h=0;for(int c:cs){int k=++tot;U[k]=U[c];D[k]=c;D[U[c]]=k;U[c]=k;C[k]=c;S[c]++;if(!cost)SA[c]++;rowid[k]=rr;if(!h){h=k;L[k]=R[k]=k;}else{L[k]=L[h];R[k]=h;R[L[h]]=k;L[h]=k;}}
 }cerr<<"options "<<rid.size()<<" aff "<<count(price.begin(),price.end(),0)<<endl;
 nodes=0;bool ok=dfs(0,0);cout<<"found "<<ok<<" nodes "<<nodes<<endl;
 if(ok)for(int rr:chosen){auto [p,j]=rid[rr];auto o=pools[p][j];cout<<P[p]<<" ";for(int x:maps[o.mi].f)cout<<x;cout<<endl;}
}

```
The total node tally above counts each normalized original triple only once; all 118 REQ prefixes are distinct. Complete coverage of all pair orbits follows by enumerating the plane-preserving affine transformations as described.

## Archive links
- [Zero-target sign cube two trades](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/marked-ternary-carry/zero-target-sign-cube-two-trades.md): balancing signs differs from equality of pooled XOR, as the 2→3 phase transition and completion obstruction show.
- [Fermat slot repair cover cliques](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/fermat-slot-repair-cover-cliques.md): local cover families and simultaneous completion can have very different feasibility.
- [Four-sheet matching warm recovery](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/four-sheet-matching-singleton-warm-recovery.md): a local replaceable contact is not enough to recover all the shared sheets.
- Peer [ternary minimum top-marginal phase](https://github.com/eliottcassidy2000/math/commit/20a003f84527775e0ca1204bb95ba5316295ea60) and [Mac Lane height barriers](https://github.com/eliottcassidy2000/math/commit/beb71032dc8f846d00057bdeb1c8c7f31bb99f6b) are separate constraints on named local modifications; here the cost2 minimum itself protects against all triple changes, despite complete local examples off the wall.

No cryptographic or general Moore existence claim.
