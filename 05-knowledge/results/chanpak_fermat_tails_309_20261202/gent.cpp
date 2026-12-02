#include <bits/stdc++.h>
using namespace std;
uint32_t canon(const vector<int> &a){
 int n=a.size();
 vector<int> p(n),d(n);
 iota(p.begin(),p.end(),0);
 for(int i=0;i<n;i++) d[i]=__builtin_popcount(a[i]);
 sort(p.begin(),p.end(),[&](int i,int j){return d[i]<d[j] || (d[i]==d[j]&&i<j);});
 vector<pair<int,int>> g;
 for(int i=0;i<n;){int j=i+1;while(j<n&&d[p[i]]==d[p[j]])++j;if(j>i+1)g.push_back({i,j});i=j;}
 uint32_t best=UINT_MAX;
 auto f=[&](auto &&f,int w)->void {
  if(w==(int)g.size()){
   uint32_t k=0;int b=0;for(int i=0;i<n;i++)for(int j=i+1;j<n;j++,b++)k|=((a[p[i]]>>p[j])&1u)<<b;
   best=min(best,k);return;
  }
  auto [x,y]=g[w];do{f(f,w+1);}while(next_permutation(p.begin()+x,p.begin()+y));
 };
 f(f,0);return best;
}
int main(int argc,char **argv){
 int n=atoi(argv[argc-1]);bool str=(argc>2&&string(argv[1]).find('c')!=string::npos);
 vector<uint32_t> last{0};
 for(int k=2;k<=n;k++){
  unordered_set<uint32_t> out;
  for(auto w:last){vector<int>a(k);int b=0;
   for(int i=0;i<k-1;i++)for(int j=i+1;j<k-1;j++,b++)if(w>>b&1)a[i]|=1<<j;else a[j]|=1<<i;
   for(int t=0;t<1<<(k-1);t++){
    a[k-1]=t;
    for(int i=0;i<k-1;i++)a[i]=(a[i]&((1<<(k-1))-1))|((!(t>>i&1))<<(k-1));
    out.insert(canon(a));
   }
  }
  last.assign(out.begin(),out.end());sort(last.begin(),last.end());
 }
 for(auto w:last){int N=n*(n-1)/2;
  if(str){vector<int>a(n);int b=0;for(int i=0;i<n;i++)for(int j=i+1;j<n;j++,b++)if(w>>b&1)a[i]|=1<<j;else a[j]|=1<<i;
   bool good=true;for(int i=0;i<n;i++){int u=1<<i,p;do{p=u;for(int j=0;j<n;j++)if(u>>j&1)u|=a[j];}while(p!=u);if(u!=(1<<n)-1){good=false;break;}}
   if(!good)continue;
  }
  for(int i=0;i<N;i++)cout<<((w>>i)&1u);cout<<'\n';
 }
}