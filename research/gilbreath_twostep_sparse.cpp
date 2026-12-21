#include <bits/stdc++.h>
using namespace std;
int main(){int Q=1<<20,N=17000000,W=209;vector<bool>s(N+1);vector<int>p;for(int i=2;i*i<=N;i++)if(!s[i])for(int j=i*i;j<=N;j+=i)s[j]=1;for(int i=3;i<=N&&p.size()<Q+2;i+=2)if(!s[i])p.push_back(i);vector<int>a;for(int i=1;i<(int)p.size();i++)a.push_back((p[i]-p[i-1])/2);
vector<int>e(W),m(W+2);int rows=0,cmp=0,gaps=0,rows2=0,cmp2=0,gaps2=0;ofstream out("/tmp/gilbreath_twostep_sparse_verified.json");out<<"[";bool first=true;
for(int j=0;j<Q;j++){int y=a[j],w=min(W,j+1),h=0;for(int i=0;i<w;i++){int old=e[i];e[i]=y;if(y>1)h=i+1;y=abs(y-old);}m[w]=m[w+1]=0;for(int i=w-1;i>=0;i--){int wt=e[i]&1; const int mark[10][2]={{0,3},{1,5},{2,2},{4,2},{6,8},{13,2},{21,9},{23,2},{38,3},{39,9}}; for(auto &b:mark)if(i==b[0]&&e[i]>=b[1])wt=max(wt,b[1]+((e[i]-b[1])&1));m[i]=max(m[i+1],wt+m[i+2]);}vector<pair<int,int>>bad;for(int i=0;i<h;i++)if(e[i]>1&&1+m[i+2]<e[i]){if(j!=7)bad.push_back({i+2,e[i]-1});cmp++;}int z=j+2<(int)a.size()?a[j+2]:0;bool g=z>1+m[0];if(g){bad.push_back({0,z-1});gaps++;}if(!bad.empty()){rows++;if(!first)out<<",";first=false;out<<"{\"j\":"<<j+1<<",\"p\":"<<p[j+1]<<",\"h\":"<<h<<",\"d\":[";for(int i=0;i<w;i++){if(i)out<<",";out<<e[i];}out<<"],\"bad\":[";for(int i=0;i<(int)bad.size();i++){if(i)out<<",";out<<"["<<bad[i].first<<","<<bad[i].second<<"]";}out<<"]}"; // full height>=2 flags
 for(int i=w-1;i>=0;i--)m[i]=max(m[i+1],(e[i]&1)+2*(e[i]>=2)+m[i+2]);
 int f=0;for(auto [k,t]:bad)if(m[k]<t){f++;if(k==0)gaps2++;else cmp2++;}
 if(f)rows2++;
}}
out<<"]";cout<<"parity rows "<<rows<<" cmp "<<cmp<<" gap "<<gaps<<" all >=2 flags fail rows "<<rows2<<" cmp "<<cmp2<<" gap "<<gaps2<<"\n";}
