#include <bits/stdc++.h>
using namespace std;
int main(int argc,char**argv){int t=argc>1?atoi(argv[1]):3;int K=1<<t;assert(t<=3);int checks=0;long long counts[10]={};
for(int mask=1;mask<(1<<K);mask++){vector<int>B;for(int p=0;p<K;p++)if(mask>>p&1)B.push_back(p);int m=B.size();vector<vector<int>>id(t+1);int n=2;id[0]={1};for(int l=1;l<=t;l++){id[l].assign(1<<l,-1);for(int p:B){int z=p>>(t-l);if(id[l][z]<0)id[l][z]=n++;}}
int N=1<<n;vector<array<int,3>> adj(N);vector<unsigned> feat(N);vector<int>col(N);
for(int x=0;x<N;x++){int c=x&1,d=(x>>1)&1;int y=x^(c<<1);for(int l=1;l<=t;l++)for(int p=0;p<(1<<l);p++)if(id[l][p]>=0){int a=l==1?c:((x>>id[l-2][p>>2])&1)^((p>>1)&1);int b=((x>>id[l-1][p>>1])&1)^(p&1);y^=(a|b)<<id[l][p];}
adj[x]={y,y^1,y^1^(c?0:2)};col[y]++;col[y^1]++;col[y^1^(c?0:2)]+=2;
unsigned f=0;for(int j=0;j<m;j++){int p=B[j];int a=((x>>id[t-1][p>>1])&1)^(p&1);int b=(x>>id[t][p])&1;f|=(a|b)<<(2*j);f|=(a|(b^1))<<(2*j+1);}feat[x]=f;}
for(int z:col)assert(z==4);

int sign=(m&1)?1:-1;for(int start=0;start<2;start++){function<void(int,int,unsigned,long long)> dfs=[&](int x,int depth,unsigned parity,long long w){if(depth&&x==start){bool ok=true;for(int j=0;j<m;j++)if(((parity>>(2*j))&3)==3){ok=false;break;}if(ok)counts[depth]+=sign*w;}if(depth==9)return;unsigned p=parity^feat[x];dfs(adj[x][0],depth+1,p,w);dfs(adj[x][1],depth+1,p,w);dfs(adj[x][2],depth+1,p,2*w);};dfs(start,0,0,1);}
}
for(int p=1;p<=9;p++)cout<<p<<" "<<counts[p]<<endl;
}
