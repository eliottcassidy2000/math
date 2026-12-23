#include <bits/stdc++.h>
using namespace std;
using U=uint64_t; using Bits=vector<U>;
struct Rel{U mask;int c;};
map<int,vector<Rel>> bank[7]; set<int> pref[7];
int key(vector<int> a){int k=0;for(int d:a)k=k*7+d;return k;}
vector<int> decode(int k){vector<int>a;while(k){a.push_back(k%7);k/=7;}reverse(a.begin(),a.end());return a;}
vector<array<int,3>> T; vector<pair<int,int>> E;int eidx[6][6];
struct Mark{int g;vector<pair<int,int>> es;vector<int>d;};
struct Result{long long B=0,covered=0,skips=0,leaves=0,nodes=0,symSkip=0;int bad=0,maxCross=0;};
Bits band(const Bits&a,const Bits&b){Bits x(a.size());for(int i=0;i<(int)a.size();i++)x[i]=a[i]&b[i];return x;}
bool inter(const Bits&a,const Bits&b){for(int i=0;i<(int)a.size();i++)if(a[i]&b[i])return true;return false;}
struct Solver{
int mask,n,m; vector<int>a,R,r,om,pinPro;vector<pair<int,int>> e;vector<Mark> marks;unordered_map<U,vector<int>> nextCache;vector<vector<int>> autoE;vector<int>P;unordered_map<int,bool> cache;Result res;
bool ok(int pin,int one){int k=pin|(one<<m);auto f=cache.find(k);if(f!=cache.end())return f->second;bool w=false;for(int x:P)if((x&pin)==one){w=true;break;}cache[k]=w;return w;}
bool hits(int s){for(int x:om)if(!(x&s))return false;return true;}
Solver(int mask):mask(mask){r.assign(6,0); vector<array<int,3>> O;vector<int>allowed;
for(int j=0;j<20;j++){auto t=T[j];if(mask>>j&1){O.push_back(t);for(int i:t)r[i]++;}else allowed.push_back((1<<eidx[t[0]][t[1]])|(1<<eidx[t[0]][t[2]])|(1<<eidx[t[1]][t[2]]));}
for(int i=0;i<6;i++)if(r[i]>=2){a.push_back(i);R.push_back(r[i]);} n=a.size();for(int i=0;i<n;i++)for(int j=i+1;j<n;j++){e.push_back({i,j});pinPro.push_back(eidx[a[i]][a[j]]);}m=e.size();
for(auto t:O){int v=0;for(int i=0;i<n;i++)if(find(t.begin(),t.end(),a[i])!=t.end())v|=1<<i;om.push_back(v);}
set<int> proj;for(int x=0;x<(1<<15);x++){bool valid=true;for(int g:allowed)if((x&g)==0||(x&g)==g){valid=false;break;}if(valid){int p=0;for(int i=0;i<m;i++)p|=((x>>pinPro[i])&1)<<i;proj.insert(p);}}P.assign(proj.begin(),proj.end());
for(int g=1;g<(1<<m);g++){Mark z;z.g=g;z.d.assign(n,0);for(int i=0;i<m;i++)if(g>>i&1){auto [a,b]=e[i];z.es.push_back({a,b});z.d[a]++;z.d[b]++;}bool good=true;for(int i=0;i<n;i++)if(z.d[i]>R[i]||(z.d[i]&&!pref[R[i]].count(z.d[i]))){good=false;break;}if(good)marks.push_back(move(z));}
vector<int> perm={0,1,2,3,4,5};
do{int om2=0;for(auto t:O){array<int,3> tt={perm[t[0]],perm[t[1]],perm[t[2]]};sort(tt.begin(),tt.end());om2|=1<<(find(T.begin(),T.end(),tt)-T.begin());}if(om2!=mask)continue;
vector<int> mp(m);for(int j=0;j<m;j++){auto [x,y]=e[j];int u=find(a.begin(),a.end(),perm[a[x]])-a.begin(),v=find(a.begin(),a.end(),perm[a[y]])-a.begin();if(u>v)swap(u,v);mp[j]=find(e.begin(),e.end(),make_pair(u,v))-e.begin();}autoE.push_back(mp);
}while(next_permutation(perm.begin(),perm.end()));
}
void process(vector<int>&ms){if(autoE.size()>1&&!ms.empty()){vector<int>original;for(int j:ms)original.push_back(marks[j].g);for(auto &mp:autoE){vector<int> w;for(int g:original){int x=0;for(int j=0;j<m;j++)if(g>>j&1)x|=1<<mp[j];w.push_back(x);}sort(w.begin(),w.end());if(w<original){res.symSkip++;return;}}}
vector<vector<pair<int,int>>>inc(n);for(int j=0;j<(int)ms.size();j++)for(int i=0;i<n;i++)if(marks[ms[j]].d[i])inc[i].push_back({j,marks[ms[j]].d[i]});
vector<const vector<Rel>*>opts(n);vector<int>b(n);int potential=0;for(int i=0;i<n;i++){vector<int>d;for(auto [j,v]:inc[i]){d.push_back(v);b[i]+=v;}auto p=bank[R[i]].find(key(d));if(p==bank[R[i]].end())return;opts[i]=&p->second;for(auto z:*opts[i])if(z.c+b[i]==R[i])potential|=1<<i;}
res.B++;if(!hits(potential)){res.skips++;return;}
int Xn=0;map<pair<int,int>,int>ids;auto get=[&](int i,int j){auto p=make_pair(i,j);auto f=ids.find(p);if(f!=ids.end())return f->second;ids[p]=Xn;return Xn++;};vector<array<int,3>>B;for(int j=0;j<(int)ms.size();j++)for(auto [u,v]:marks[ms[j]].es){int k=find(e.begin(),e.end(),make_pair(u,v))-e.begin();B.push_back({get(u,j),get(v,j),k});}vector<vector<int>>X(n);for(int i=0;i<n;i++)for(auto [j,d]:inc[i])X[i].push_back(get(i,j));res.maxCross=max(res.maxCross,Xn);if(Xn>25){cerr<<"Xn limit";exit(2);}
vector<vector<int>>patterns;for(int x=0;x<(1<<Xn);x++){int pin=0,one=0;bool valid=true;for(auto t:B){int u=(x>>t[0])&1,v=(x>>t[1])&1,j=t[2];if(u!=v)continue;int c=1-u,k=1<<j;if((pin&k)&&(((one>>j)&1)!=c)){valid=false;break;}pin|=k;if(c)one|=k;}if(!valid||!ok(pin,one))continue;vector<int>p(n);for(int i=0;i<n;i++)for(int j=0;j<(int)X[i].size();j++)p[i]|=((x>>X[i][j])&1)<<j;patterns.push_back(move(p));}
int nw=(patterns.size()+63)/64; Bits full(nw,~0ULL);if(nw&&patterns.size()%64)full.back()=(1ULL<<(patterns.size()%64))-1;
vector<vector<Bits>>by(n);for(int i=0;i<n;i++)by[i].assign(1<<X[i].size(),Bits(nw,0));
for(int j=0;j<(int)patterns.size();j++)for(int i=0;i<n;i++)by[i][patterns[j][i]][j/64]|=1ULL<<(j%64);
vector<vector<Bits>>op(n);for(int i=0;i<n;i++)for(auto z:*opts[i]){Bits q(nw,0);for(int j=0;j<(int)by[i].size();j++)if(z.mask>>j&1)for(int w=0;w<nw;w++)q[w]|=by[i][j][w];op[i].push_back(move(q));}
vector<Bits>suf(n+1);suf[n]=full;for(int i=n-1;i>=0;i--){suf[i]=suf[i+1];for(auto &q:op[i])for(int w=0;w<nw;w++)suf[i][w]&=q[w];}
function<void(int,const Bits&,int)> rec=[&](int i,const Bits&mask,int sat){if(!hits(sat|(potential&~((1<<i)-1))))return;if(inter(mask,suf[i])){res.covered++;return;}if(i==n){res.leaves++;if(!inter(mask,full))res.bad++;return;}for(int j=0;j<(int)op[i].size();j++){int next=sat|((b[i]+(*opts[i])[j].c==R[i])?1<<i:0);rec(i+1,band(mask,op[i][j]),next);}};rec(0,full,0);
}
void dfs(int start,vector<int>&ms,vector<vector<int>>&ds){res.nodes++;process(ms);vector<int> allowed(n,1);U id=0;for(int i=0;i<n;i++){for(int d=1;d<=R[i];d++){auto u=ds[i];u.push_back(d);sort(u.begin(),u.end());if(pref[R[i]].count(key(u)))allowed[i]|=1<<d;}id|=U(allowed[i])<<(7*i);}auto f=nextCache.find(id);if(f==nextCache.end()){vector<int> cand;for(int j=0;j<(int)marks.size();j++){auto &g=marks[j];bool yes=true;for(int i=0;i<n;i++)if(!(allowed[i]>>g.d[i]&1)){yes=false;break;}if(yes)cand.push_back(j);}f=nextCache.emplace(id,move(cand)).first;}const auto &cand=f->second;for(auto it=lower_bound(cand.begin(),cand.end(),start);it!=cand.end();it++){int j=*it;auto &g=marks[j];auto dd=ds;for(int i=0;i<n;i++)if(g.d[i]){dd[i].push_back(g.d[i]);sort(dd[i].begin(),dd[i].end());}ms.push_back(j);dfs(j,ms,dd);ms.pop_back();}}
Result run(){vector<int>ms;vector<vector<int>>d(n);dfs(0,ms,d);return res;}
};
int main(int argc,char**argv){ifstream f("/tmp/res6bank.txt");int r,k,n;while(f>>r>>k>>n){auto &v=bank[r][k];for(int j=0;j<n;j++){U m;int c;f>>m>>c;v.push_back({m,c});}auto d=decode(k);sort(d.begin(),d.end());for(int s=0;s<(1<<d.size());s++){vector<int>x;for(int j=0;j<(int)d.size();j++)if(s>>j&1)x.push_back(d[j]);pref[r].insert(key(x));}}
for(int i=0;i<6;i++)for(int j=i+1;j<6;j++){eidx[i][j]=E.size();E.push_back({i,j});}for(int i=0;i<6;i++)for(int j=i+1;j<6;j++)for(int k=j+1;k<6;k++)T.push_back({i,j,k});
ifstream g("/tmp/res6reps.txt");vector<int>rep;while(g>>k)rep.push_back(k);int lo=argc>1?atoi(argv[1]):0,hi=argc>2?atoi(argv[2]):rep.size();for(int i=lo;i<hi;i++){Solver s(rep[i]);auto x=s.run();cout<<"{\"i\":"<<i<<",\"m\":"<<rep[i]<<",\"Bpatterns\":"<<x.B<<",\"bankTuples\":"<<x.leaves<<",\"covered\":"<<x.covered<<",\"skips\":"<<x.skips<<",\"bad\":"<<x.bad<<",\"maxCross\":"<<x.maxCross<<",\"nodes\":"<<x.nodes<<",\"symSkip\":"<<x.symSkip<<"}"<<endl;}
}
