#include <bits/stdc++.h>
using namespace std;
using U=uint64_t;
int n, deg[10], adj[10][10], best=99;
long long gen, passed;
vector<U> charts;
vector<pair<int,int>> es;
int P[10];
int F(int a){return P[a]==a?a:P[a]=F(P[a]);}
bool join(int a,int b){a=F(a);b=F(b);if(a==b)return false;P[a]=b;return true;}
int bit(int x){return __builtin_ctz((unsigned)x);}
void process(){
 ++gen; es.clear(); for(int a=0;a<n;a++)for(int b=a+1;b<n;b++)for(int k=0;k<adj[a][b];k++)es.emplace_back(a,b);
 int E=es.size(), all=(1<<E)-1;
 iota(P,P+n,0);
 int tree=0;vector<int> extra, at[10];
 int incident[10]={};
 for(int i=0;i<E;i++){auto[a,b]=es[i];incident[a]|=1<<i;incident[b]|=1<<i;if(join(a,b)){tree|=1<<i;at[a].push_back(i);at[b].push_back(i);}else extra.push_back(i);}
 if((int)extra.size()!=n/2+1)return; // connected
 vector<int> basis;
 auto dfs=[&](auto&& df,int a,int p,int b)->int{if(a==b)return 0;for(int e:at[a]){int t=es[e].first^es[e].second^a;if(t!=p){int z=df(df,t,a,b);if(z!=-1)return z|(1<<e);}}return -1;};
 int united=0;
 for(int e:extra){auto[a,b]=es[e];int z=(1<<e)|dfs(dfs,a,-1,b);basis.push_back(z);united|=z;}
 if(united!=all)return; // bridge: never used
 int B=1<<basis.size(), v[64]={};
 U good=0, us[15]={}, chords[15]={};
 for(int s=1;s<B;s++){
   int m=v[s]=v[s&(s-1)]^basis[bit(s)], comp=m&-m, pend=comp;
   while(pend){int e=bit(pend);pend&=pend-1;auto[a,b]=es[e];int more=(incident[a]|incident[b])&m&~comp;comp|=more;pend|=more;}
   if(comp!=m)continue;
   good|=U(1)<<s;
   for(int e=0;e<E;e++){auto[a,b]=es[e];if(m&(1<<e))us[e]|=U(1)<<s;else if((incident[a]&m)&&(incident[b]&m))chords[e]|=U(1)<<s;}
 }
 if(__builtin_popcountll(good)<13)return;
 for(U C:charts){
   U bad=C&~good;
   if(__builtin_popcountll(bad)>3)continue;
   U rem=C&good;
   int need=3-__builtin_popcountll(bad);
   auto test=[&](U D){
    bool valid=true;int cost=0;
    for(int i=0;i<E;){int j=i,keep=0;while(j<E && es[i]==es[j]){if(!(us[j]&D)){valid=false;break;}keep|=!(chords[j]&D);j++;}if(!valid)break;cost+=j-i-keep;i=j;}
    if(!valid)return;
    ++passed;
    if(cost<best){best=cost;cout<<"n="<<n<<" min subdivisions "<<cost<<" total "<<n+cost<<" chart "<<hex<<C<<" puncture "<<D<<dec<<" edges";for(auto[a,b]:es)cout<<" "<<a<<","<<b;cout<<" basis";for(int z:basis)cout<<" "<<z;cout<<endl;}
   };
   auto pick=[&](auto&& p,U avail,U left,int k)->void{if(!k){test(left);return;}for(;__builtin_popcountll(avail)>=k;avail&=avail-1){U e=avail&-avail;p(p,avail^e,left^e,k-1);}};
   pick(pick,rem,rem,need);
 }
}
void run(int a);
void fillrow(int a,int b,int need){
 if(!need){run(a+1);return;}
 if(b==n)return;
 int cap=min(deg[b],need);
 for(int i=0;i<=cap;i++){adj[a][b]=i;deg[b]-=i;fillrow(a,b+1,need-i);deg[b]+=i;}
 adj[a][b]=0;
}
void run(int a){if(a==n){process();return;}fillrow(a,a+1,deg[a]);}
int main(int argc,char**argv){n=atoi(argv[1]);int B=1<<(n/2+1);
 if(n==8){for(int b=1;b<B;b++){U C=0;for(int x=0;x<B;x++)if(__builtin_parity(b&x))C|=U(1)<<x;charts.push_back(C);}}
 else{for(int a=1;a<B;a++)for(int b=1;b<B;b++)if(b!=a&&b<(a^b)){U C=0;for(int x=0;x<B;x++)if(!__builtin_parity(a&x)&&__builtin_parity(b&x))C|=U(1)<<x;charts.push_back(C);}}
 for(auto v:vector<vector<int>>{{1,1,1},{2,1},{3}}){fill(deg,deg+n,3);for(int i=0;i<(int)v.size();i++){adj[0][i+1]=v[i];deg[i+1]-=v[i];}run(1);for(int i=0;i<(int)v.size();i++)adj[0][i+1]=0;}
 cout<<"n "<<n<<" generated "<<gen<<" valid labeled charts "<<passed<<" best "<<best<<endl;
}
