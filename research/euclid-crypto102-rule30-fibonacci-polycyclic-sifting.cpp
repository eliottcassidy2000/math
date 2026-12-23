#include <bits/stdc++.h>
using namespace std;using U=uint64_t;using I=uint64_t;
vector<int> pw,pu,pzu;int dz,dw,du;
vector<I> TPW,TPU,TPZU;
vector<I> table(int n,vector<int>const&p){vector<I> m(n),t(1ULL<<n);for(int j=0;j<(int)p.size();j++)m[p[j]]|=1ULL<<j;for(I x=1;x<t.size();x++)t[x]=t[x&(x-1)]|m[__builtin_ctzll(x)];return t;}
inline I lift(I x,vector<int>const&p){return (&p==&pw?TPW:(&p==&pu?TPU:TPZU))[x];}
struct T{I d=0,g=0,e=0,a=0,b=0,c=0,f=0;int l=0;bool operator<(T const&o)const{return tie(d,g,e,a,b,c,f,l)<tie(o.d,o.g,o.e,o.a,o.b,o.c,o.f,o.l);}};
T mul(T A,T B){I D=lift(A.d,pzu),G=lift(A.g,pu),E=lift(A.e,pu);return {A.d^B.d,A.g^B.g,A.e^B.e^(B.g&lift(A.d,pw)),A.a^B.a,A.b^B.b^(B.a&((G&~D)^E))^(B.c&G),A.c^B.c^(B.a&D),A.f^B.f^(B.a&D&E)^(B.b&D)^(B.c&E),A.l^B.l};}
T inv(T A){T B;B.d=A.d;B.g=A.g;B.e=A.e^(A.g&lift(A.d,pw));I D=lift(A.d,pzu),G=lift(A.g,pu),E=lift(A.e,pu);B.a=A.a;B.c=A.c^(B.a&D);B.b=A.b^(B.a&((G&~D)^E))^(B.c&G);B.f=A.f^(B.a&D&E)^(B.b&D)^(B.c&E);B.l=A.l;return B;}
bool zero(T a){return !(a.d|a.g|a.e|a.a|a.b|a.c|a.f|a.l);}
T comm(T a,T b){return mul(mul(mul(a,b),inv(a)),inv(b));}
struct TG{
 vector<T> piv,iv,list;vector<char> has;
 TG():piv(512),iv(512),has(512){}
 int lead(T const&a){I v[]={a.d,a.g,a.a,(I)a.l,a.e,a.c,a.b,a.f};int widths[]={dz,dw,du,1,dw,du,du,du};int off=0;for(int j=0;j<8;j++){if(v[j])return off+__builtin_ctzll(v[j]);off+=widths[j];}return -1;}
 void add(T a){vector<T>pending{a};while(!pending.empty()){a=pending.back();pending.pop_back();int p;while((p=lead(a))>=0){if(has[p]){a=mul(a,iv[p]);continue;}for(auto b:list){T q=comm(a,b);if(!zero(q))pending.push_back(q);}T q=mul(a,a);if(!zero(q))pending.push_back(q);piv[p]=a;iv[p]=inv(a);has[p]=1;list.push_back(a);break;}}}
 bool contains(T a){int p;while((p=lead(a))>=0){if(!has[p])return false;a=mul(a,iv[p]);}return true;}
};
struct S{I d=0,g=0,e=0;int l=0;};
S mul(S a,S b){return {a.d^b.d,a.g^b.g,a.e^b.e^(b.g&lift(a.d,pu)),a.l^b.l};}
S inv(S a){return {a.d,a.g,a.e^(a.g&lift(a.d,pu)),a.l};}
S comm(S a,S b){return mul(mul(mul(a,b),inv(a)),inv(b));}
struct SG{S piv[64]={};bool has[64]={};I cp[64]={};vector<S>list;
 U proj(S a){return (U)a.d|((U)a.g<<dw)|((U)a.l<<(dw+du));}
 void central(S a){assert(!(a.d|a.g|a.l));I z=a.e;while(z){int p=63-__builtin_clzll(z);if(cp[p])z^=cp[p];else{cp[p]=z;return;}}}
 void add(S a){while(proj(a)){int p=63-__builtin_clzll(proj(a));if(has[p])a=mul(a,inv(piv[p]));else{for(S b:list)central(comm(a,b));central(mul(a,a));piv[p]=a;list.push_back(a);has[p]=1;return;}}central(a);}
 vector<S> gens(){vector<S>r=list;for(I p:cp)if(p)r.push_back({0,0,p,0});return r;}
};
struct Bin{U p[64]={};int r=0;void add(U x){while(x){int k=63-__builtin_clzll(x);if(p[k])x^=p[k];else{p[k]=x;r++;break;}}}};
vector<vector<int>> fib(int D){vector<vector<int>> M={{0},{0,1}};for(int d=2;d<=D;d++){auto a=M[d-1];for(int x:M[d-2])a.push_back((1<<(d-1))+x);M.push_back(a);}return M;}
int main(int argc,char**argv){int t=argc>1?atoi(argv[1]):3;auto M=fib(t+3);auto Z=M[t+1],W=M[t+2],V=M[t+3];dz=Z.size();dw=W.size();du=V.size();assert(dz<=16&&dw+du<64&&du<63);
for(int j:W)pw.push_back(find(Z.begin(),Z.end(),j>>1)-Z.begin());for(int j:V){pu.push_back(find(W.begin(),W.end(),j>>1)-W.begin());pzu.push_back(pw[pu.back()]);}
TPW=table(dz,pw);TPU=table(dw,pu);TPZU=table(dz,pzu);
vector<vector<int>>id(t+1);id[0]={1};int n=2;for(int l=1;l<=t;l++){id[l].assign(1<<l,-1);for(int p:M[l])id[l][p]=n++;}int N=1<<n;vector<array<int,3>>adj(N);vector<T>edge(N),path(N);vector<int>col(N);
for(int x=0;x<N;x++){int c=x&1;int y=x^(c<<1);for(int l=1;l<=t;l++)for(int p:M[l]){int a=l==1?c:((x>>id[l-2][p>>2])&1)^((p>>1)&1);int b=((x>>id[l-1][p>>1])&1)^(p&1);y^=(a|b)<<id[l][p];}adj[x]={y,y^1,y^1^(c?0:2)};col[y]++;col[y^1]++;col[y^1^(c?0:2)]+=2;
T A;A.l=1;for(int j=0;j<dz;j++){int p=Z[j],a=((x>>id[t-1][p>>2])&1)^((p>>1)&1),b=((x>>id[t][p>>1])&1)^(p&1);A.d|=(a|b)<<j;}
for(int j=0;j<dw;j++){int p=W[j],a=((x>>id[t][p>>2])&1)^((p>>1)&1),b=p&1;A.g|=(1^a)<<j;A.e|=(a|b)<<j;}
for(int j=0;j<du;j++){int p=V[j],a=(p>>1)&1,b=p&1;A.a|=1ULL<<j;A.b|=I(1^b)<<j;A.c|=I(1^a)<<j;A.f|=I(a|b)<<j;}edge[x]=A;assert(zero(mul(A,inv(A))));assert(zero(mul(inv(A),A)));}
for(int j:col)assert(j==4);
vector<int>dist(N,-1),q={0};dist[0]=0;int h=0;for(int i=0;i<(int)q.size();i++){int x=q[i];for(int y:adj[x])if(dist[y]<0){dist[y]=dist[x]+1;path[y]=mul(path[x],edge[x]);q.push_back(y);}else h=gcd(h,dist[x]+1-dist[y]);}
assert((int)q.size()==N&&abs(h)==1);
TG group;vector<T>ipath(N);for(int x:q)ipath[x]=inv(path[x]);for(int x:q)for(int y:adj[x])group.add(mul(mul(path[x],edge[x]),ipath[y]));auto G=group.list;for(int x:q)for(int y:adj[x])assert(group.contains(mul(mul(path[x],edge[x]),ipath[y])));cerr<<"all root-loop membership checks passed"<<endl;
cerr<<"base "<<N<<" ranks "<<n<<" "<<dz<<" "<<dw<<" "<<du<<" compressed root generators "<<G.size()<<endl;
vector<T>zrep(1<<dz),zinv(1<<dz);vector<char>seen(1<<dz);seen[0]=1;vector<I>zs={0};T zp[16];bool zh[16]={};for(T a:G){while(a.d){int j=63-__builtin_clzll(a.d);if(zh[j])a=mul(a,inv(zp[j]));else{zh[j]=1;zp[j]=a;break;}}}
for(int j=0;j<dz;j++)if(zh[j]){int t=zs.size();for(int i=0;i<t;i++){I s=zs[i],u=s^zp[j].d;assert(!seen[u]);seen[u]=1;zs.push_back(u);zrep[u]=mul(zrep[s],zp[j]);zinv[u]=inv(zrep[u]);}}
assert((int)zs.size()==(1<<dz));
SG K;uint64_t loops=0;for(I z:zs)for(T a:G){T v=mul(mul(zrep[z],a),zinv[z^a.d]);assert(!v.d);K.add({v.e,v.c,v.f,v.l});loops++;}
auto gs=K.gens();cerr<<"z orbit "<<zs.size()<<" Schreier loops "<<loops<<" compressed "<<gs.size()<<endl;
S wp[32];bool wh[32]={};vector<S>B,ker;for(S a:gs){while(a.d){int i=63-__builtin_clzll(a.d);if(wh[i])a=mul(a,inv(wp[i]));else{for(S b:B)ker.push_back(comm(a,b));ker.push_back(mul(a,a));wh[i]=1;wp[i]=a;B.push_back(a);break;}}if(!a.d)ker.push_back(a);}
int nr=ker.size();for(S a:B)for(int j=0;j<nr;j++)ker.push_back(comm(a,ker[j]));
Bin u,aug;for(S a:ker){assert(!a.d);assert((a.e>>du)==0);u.add(a.e);aug.add((U)a.e|((U)a.l<<du));}
if(aug.r==u.r){U piv[64]={};int rhs[64]={};for(U x:aug.p)if(x){int r=x>>du;U z=x&((1ULL<<du)-1);while(z){int j=63-__builtin_clzll(z);if(piv[j]){z^=piv[j];r^=rhs[j];}else{piv[j]=z;rhs[j]=r;break;}}if(!z)assert(!r);}U f=0;for(int j=0;j<du;j++)if(piv[j]){int r=rhs[j]^__builtin_parityll(f&piv[j]);if(r)f|=1ULL<<j;}assert(__builtin_popcountll(f)>0);cerr<<"odd gauge "<<f<<" support";for(int j=0;j<du;j++)if(f>>j&1)cerr<<" "<<V[j];cerr<<endl;for(S a:ker)assert(__builtin_parityll(f&a.e)==a.l);}
cout<<"depth "<<t+3<<" base bits "<<n<<" z "<<dz<<" w "<<dw<<" u "<<du<<" ranks "<<__builtin_ctz((unsigned)zs.size())<<" "<<B.size()<<" "<<u.r<<" augmented "<<aug.r<<" total bits "<<n+__builtin_ctz((unsigned)zs.size())+B.size()+u.r<<endl;
}
