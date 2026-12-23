#include <bits/stdc++.h>
using namespace std;
int main(int argc,char**argv){int t=argc>1?atoi(argv[1]):3;int K=1<<t;assert(t<=3);int checks=0;
for(int mask=1;mask<(1<<K);mask++){vector<int>B;for(int p=0;p<K;p++)if(mask>>p&1)B.push_back(p);int m=B.size();vector<vector<int>>id(t+1);int n=2;id[0]={1};for(int l=1;l<=t;l++){id[l].assign(1<<l,-1);for(int p:B){int z=p>>(t-l);if(id[l][z]<0)id[l][z]=n++;}}
int N=1<<n;vector<array<int,3>> adj(N);vector<unsigned> feat(N);vector<int>col(N);
for(int x=0;x<N;x++){int c=x&1,d=(x>>1)&1;int y=x^(c<<1);for(int l=1;l<=t;l++)for(int p=0;p<(1<<l);p++)if(id[l][p]>=0){int a=l==1?c:((x>>id[l-2][p>>2])&1)^((p>>1)&1);int b=((x>>id[l-1][p>>1])&1)^(p&1);y^=(a|b)<<id[l][p];}
adj[x]={y,y^1,y^1^(c?0:2)};col[y]++;col[y^1]++;col[y^1^(c?0:2)]+=2;
unsigned f=0;for(int j=0;j<m;j++){int p=B[j];int a=((x>>id[t-1][p>>1])&1)^(p&1);int b=(x>>id[t][p])&1;f|=(a|b)<<(2*j);f|=(a|(b^1))<<(2*j+1);}feat[x]=f;}
for(int z:col)assert(z==4);
vector<int>comp(N,-1),dist(N);vector<unsigned>acc(N);int C=0;for(int root=0;root<N;root++)if(comp[root]<0){vector<int>q={root};comp[root]=C;dist[root]=0;acc[root]=0;int h=0;for(int i=0;i<(int)q.size();i++){int x=q[i];for(int y:adj[x]){if(comp[y]<0){comp[y]=C;dist[y]=dist[x]+1;acc[y]=acc[x]^feat[x];q.push_back(y);}else {assert(comp[y]==C);h=gcd(h,dist[x]+1-dist[y]);}}}
h=abs(h);assert(h>0);unsigned pivot[20]={};int rank=0;
for(int x:q)for(int y:adj[x]){int k=dist[x]+1-dist[y];assert(k%h==0);unsigned a=acc[x]^feat[x]^acc[y];a|=((k/h)&1)<<(2*m);while(a){int p=31-__builtin_clz(a);if(pivot[p])a^=pivot[p];else{pivot[p]=a;rank++;break;}}}
int starts=(comp[0]==C)+(comp[1]==C);if(starts){assert(starts==2);cerr<<"BASIS "<<mask<<" "<<q.size()<<" "<<h<<" "<<acc[1];for(unsigned z:pivot)if(z)cerr<<" "<<z;cerr<<endl;long long sum[2]={};int cnt[2]={};int co[4]={3,1,1,-1};for(unsigned f=0;f<(1u<<(2*m));f++){long long w=1;for(int j=0;j<m;j++)w*=co[(f>>(2*j))&3];if(!(m&1))w=-w;for(int z=0;z<2;z++){unsigned g=f|(z<<(2*m));bool ok=true;for(unsigned a:pivot)if(__builtin_parity(a&g)){ok=false;break;}if(ok){sum[z]+=w;cnt[z]++;}}}
cout<<mask<<" "<<m<<" "<<q.size()<<" "<<starts<<" "<<h<<" "<<rank<<" "<<sum[0]<<" "<<sum[1]<<" "<<cnt[0]<<" "<<cnt[1]<<endl;}
C++;checks+=q.size();}cerr<<mask<<" "<<N<<" "<<C<<endl;assert(checks>=N);
}
}
