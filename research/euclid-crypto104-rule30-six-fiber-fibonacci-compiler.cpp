#include <bits/stdc++.h>
using namespace std;using W=uint32_t;
struct T{vector<W> f;bool l=false;};
struct Ctx{
 vector<int>par,dep,off;int n=0,bits=1;
 Ctx(vector<int> P):par(move(P)){n=par.size();dep.resize(n);off.resize(n);for(int j=0;j<n;j++){dep[j]=par[j]<0?0:dep[par[j]]+1;assert(dep[j]<=5);off[j]=bits;bits+=1<<dep[j];}}
 T zero()const{return {vector<W>(n),false};}
 int lead(T const&a)const{if(a.l)return 0;for(int j=0;j<n;j++)if(a.f[j]){W z=a.f[j];int D=dep[j];for(int i=0;i<D;i++){int k=1<<i;for(int m=0;m<(1<<D);m++)if(m&k)z^=((z>>(m^k))&1u)<<m;}assert(z);return off[j]+((1<<D)-1-(31-__builtin_clz(z)));}return -1;}
 void maps(T const&a,vector<array<unsigned char,32>>&P)const{P.resize(n);for(int j=0;j<n;j++){int d=dep[j];if(!d){P[j][0]=0;continue;}int p=par[j],half=1<<(d-1);for(int x=0;x<2*half;x++){int low=x&(half-1),b=(x>=half)^((a.f[p]>>low)&1);P[j][x]=P[p][low]+b*half;}}}
 T mul(T const&a,T const&b)const{T c=zero();c.l=a.l^b.l;vector<array<unsigned char,32>>P;maps(a,P);for(int j=0;j<n;j++){W z=0;for(int x=0;x<(1<<dep[j]);x++)z|=((b.f[j]>>P[j][x])&1u)<<x;c.f[j]=a.f[j]^z;}return c;}
 T inv(T const&a)const{T b=zero();b.l=a.l;vector<array<unsigned char,32>>P;maps(a,P);for(int j=0;j<n;j++){W z=0;for(int x=0;x<(1<<dep[j]);x++)z|=((a.f[j]>>x)&1u)<<P[j][x];b.f[j]=z;}return b;}
 T comm(T const&a,T const&b)const{return mul(mul(mul(a,b),inv(a)),inv(b));}
};
struct Group{Ctx const&c;vector<T>piv,iv,list;vector<char>has;Group(Ctx const&C):c(C),piv(C.bits),iv(C.bits),has(C.bits){}
 void add(T a){vector<T>todo;todo.push_back(move(a));while(!todo.empty()){a=move(todo.back());todo.pop_back();int k;while((k=c.lead(a))>=0){if(has[k]){a=c.mul(a,iv[k]);continue;}for(auto const&b:list){T z=c.comm(a,b);if(c.lead(z)>=0)todo.push_back(move(z));}T z=c.mul(a,a);if(c.lead(z)>=0)todo.push_back(move(z));piv[k]=a;iv[k]=c.inv(a);has[k]=1;list.push_back(move(a));break;}}}
 bool contains(T a)const{int k;while((k=c.lead(a))>=0){if(!has[k])return false;a=c.mul(a,iv[k]);}return true;}
};
vector<vector<int>> fib(int D){vector<vector<int>>M={{0},{0,1}};for(int d=2;d<=D;d++){auto a=M[d-1];for(int x:M[d-2])a.push_back((1<<(d-1))+x);M.push_back(a);}return M;}
int main(int argc,char**argv){int t=argc>1?atoi(argv[1]):3,d=argc>2?atoi(argv[2]):8;assert(d-t<=6&&d>t);auto M=fib(d);vector<vector<int>>id(d+1);id[0]={1};int n=2;for(int l=1;l<=t;l++){id[l].assign(1<<l,-1);for(int p:M[l])id[l][p]=n++;}
vector<int>par,lev,pref;int nv=0;for(int l=t+1;l<=d;l++){id[l].assign(1<<l,-1);for(int p:M[l]){id[l][p]=nv++;par.push_back(l==t+1?-1:id[l-1][p>>1]);lev.push_back(l);pref.push_back(p);}}
Ctx c(par);int N=1<<n;vector<array<int,3>>adj(N);vector<T>edge(N),path(N);vector<int>col(N);
for(int x=0;x<N;x++){int cc=x&1;int y=x^(cc<<1);for(int l=1;l<=t;l++)for(int p:M[l]){int a=l==1?cc:((x>>id[l-2][p>>2])&1)^((p>>1)&1);int b=((x>>id[l-1][p>>1])&1)^(p&1);y^=(a|b)<<id[l][p];}adj[x]={y,y^1,y^1^(cc?0:2)};col[y]++;col[y^1]++;col[y^1^(cc?0:2)]+=2;
 T A=c.zero();A.l=1;for(int j=0;j<nv;j++){int l=lev[j],p=pref[j],e=c.dep[j];W z=0;for(int u=0;u<(1<<e);u++){int a=(l-2<=t?((x>>id[l-2][p>>2])&1):((u>>(e-2))&1))^((p>>1)&1);int b=(l-1<=t?((x>>id[l-1][p>>1])&1):((u>>(e-1))&1))^(p&1);z|=(a|b)<<u;}A.f[j]=z;}edge[x]=move(A);}
for(int k:col)assert(k==4);
vector<int>dist(N,-1),q={0};dist[0]=0;path[0]=c.zero();int h=0;for(int i=0;i<(int)q.size();i++){int x=q[i];for(int y:adj[x])if(dist[y]<0){dist[y]=dist[x]+1;path[y]=c.mul(path[x],edge[x]);q.push_back(y);}else h=gcd(h,dist[x]+1-dist[y]);}
assert((int)q.size()==N&&abs(h)==1);
Group G(c);vector<T>ipath(N);for(int x:q)ipath[x]=c.inv(path[x]);for(int x:q)for(int y:adj[x])G.add(c.mul(c.mul(path[x],edge[x]),ipath[y]));
cerr<<"base bits "<<n<<" states "<<N<<" fibers "<<nv<<" group bits "<<c.bits<<" generators "<<G.list.size()<<endl;
vector<T>generators=G.list;int total=n;
for(int levv=t+1;levv<=d;levv++){
 // c.parent=-1 exactly current leading layer
 int m=0;while(m<c.n&&c.par[m]<0)m++;
 if(m>63){assert(m==c.n&&m<127);using U=__uint128_t;U p[128]={},q[128]={};int ra=0,rb=0;auto add=[](U a,U* piv,int& r){while(a){int j=(a>>64)?127-__builtin_clzll((uint64_t)(a>>64)):63-__builtin_clzll((uint64_t)a);if(piv[j])a^=piv[j];else{piv[j]=a;r++;return;}}};for(auto const&A:generators){U v=0;for(int j=0;j<m;j++)if(A.f[j]&1)v|=U(1)<<j;add(v,p,ra);add(v|(U(A.l)<<m),q,rb);}total+=ra;cerr<<"final additive width "<<m<<" rank "<<ra<<" augmented "<<rb<<endl;generators={T{{},rb>ra}};break;}

 auto proj=[&](T const&a){uint64_t v=0;for(int j=0;j<m;j++)if(a.f[j]&1)v|=1ULL<<j;return v;};
 vector<T>piv(m),pi(m),B,res;vector<char>has(m);
 for(T a:generators){while(proj(a)){int k=63-__builtin_clzll(proj(a));if(has[k])a=c.mul(a,pi[k]);else{for(auto const&b:B)res.push_back(c.comm(a,b));res.push_back(c.mul(a,a));piv[k]=a;pi[k]=c.inv(a);has[k]=1;B.push_back(a);break;}}if(!proj(a))res.push_back(move(a));}
 total+=B.size();cerr<<"layer "<<levv<<" width "<<m<<" rank "<<B.size()<<" initial kernel relators "<<res.size()<<endl;
 // Normal closure inside the full, unspecialized transformation group.
 Group K(c);for(T&a:res){assert(!proj(a));K.add(move(a));}
 vector<T>Bi;for(auto &b:B)Bi.push_back(c.inv(b));
 for(int i=0;i<(int)K.list.size();i++){T a=K.list[i];for(int j=0;j<(int)B.size();j++){T z=c.mul(c.mul(Bi[j],a),B[j]);assert(!proj(z));K.add(move(z));}}
 cerr<<"normal kernel generators "<<K.list.size()<<endl;
 // Restrict first layer to zero: all remaining ancestors have first input bit zero.
 vector<int>P;for(int j=m;j<c.n;j++)P.push_back(c.par[j]<m?-1:c.par[j]-m);Ctx cn(P);Group R(cn);for(auto const&a:K.list){T z=cn.zero();z.l=a.l;for(int j=m;j<c.n;j++){W v=0;for(int x=0;x<(1<<cn.dep[j-m]);x++)v|=((a.f[j]>>(x<<1))&1u)<<x;z.f[j-m]=v;}R.add(move(z));}generators=R.list;cerr<<"restricted generators "<<generators.size()<<endl;c=move(cn);
 }
 cout<<"depth "<<d<<" full bits "<<n+nv<<" orbit log2 "<<total<<" odd "<<any_of(generators.begin(),generators.end(),[](T const&a){return a.l;})<<endl;
}
