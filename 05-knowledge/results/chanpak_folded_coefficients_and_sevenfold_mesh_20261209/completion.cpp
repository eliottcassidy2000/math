// Build: g++ -std=c++20 -O3 -march=native -fopenmp completion.cpp -o completion
// ./completion full 9; ./completion fixed 9; ./completion fixed 10
// Outputs height, number of labelled completions on the selected cube.
#include <algorithm>
#include <bit>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <string>
#include <vector>
#include <array>
#include <omp.h>
using namespace std;
struct Edge { int u,v; };
int count_paths(int n, const array<unsigned,12>& A) {
  const unsigned N=1u<<n, F=N-1;
  int dp[1<<10][10]={}; assert(n<=10);
  for(int i=0;i<n;i++) dp[1<<i][i]=1;
  for(unsigned s=1;s<N;s++) for(unsigned y=s;y;y&=y-1){
    const int i=countr_zero(y), v=dp[s][i];
    if(v) for(unsigned z=A[i]&(F^s);z;z&=z-1){unsigned b=z&-z;dp[s|b][countr_zero(z)]+=v;}
  }
  return accumulate(dp[F],dp[F]+n,0);
}
int main(int argc,char** argv){
  assert(argc==3);const bool full=string(argv[1])=="full";int n=stoi(argv[2]);
  assert(n>=3&&n<=10&&(!full||n<=9));
  int id[12][12],sg[12][12]={}; for(auto& row:id)fill(row,row+12,-1);
  array<unsigned,12> pinned{};
  for(int v=0;v<n;v++){int w=(v+1)%n;sg[v][w]=1;sg[w][v]=-1;pinned[v]|=1u<<w;}
  vector<Edge> free;
  for(int u=0;u<n;u++)for(int v=u+1;v<n;v++)if(!sg[u][v]){id[u][v]=id[v][u]=int(free.size());free.push_back({u,v});sg[u][v]=1;sg[v][u]=-1;}
  int fact=1;for(int j=2;j<=n;j++)fact*=j;
  vector<uint64_t> hist(fact/2+1);
  if(full){
    vector<int32_t> f(1ull<<free.size()); vector<int> masks, p(n);
    const int denom=1<<(n-1);
    for(int m=0;m<denom;m++){bool ok=true;int parity=0;for(int j=0;j<n;j++){if(m>>j&1)parity^=1;else if(parity){ok=false;break;}}if(ok)masks.push_back(m);}
    iota(p.begin(),p.end(),0);
    do{
      unsigned bits[12];int signs[12];for(int j=0;j<n-1;j++){int u=p[j],v=p[j+1];bits[j]=id[u][v]<0?0:1u<<id[u][v];signs[j]=sg[u][v];}
      for(unsigned m:masks){unsigned k=0;int w=1;for(;m;m&=m-1){int j=countr_zero(m);k|=bits[j];w*=signs[j];}f[k]+=w;}
    }while(next_permutation(p.begin(),p.end()));
    auto N=f.size();
    for(size_t B=1;B<N;B*=2){
      if(B<16384){
        #pragma omp parallel for schedule(static)
        for(size_t block=0;block<N;block+=2*B)for(size_t j=block;j<block+B;j++){int x=f[j],y=f[j+B];f[j]=x+y;f[j+B]=x-y;}
      }else{
        constexpr size_t chunk=8192;
        #pragma omp parallel for schedule(static)
        for(size_t k=0;k<N/2;k+=chunk){size_t begin=(k&~(B-1))*2+(k&(B-1));
          for(size_t j=begin;j<begin+chunk;j++){int x=f[j],y=f[j+B];f[j]=x+y;f[j+B]=x-y;}}
      }
    }
    for(int x:f){assert(x>0&&x%denom==0&&(x/denom)%2==1&&x/denom<(int)hist.size());hist[x/denom]++;}
  }else{
    // Reflection i -> 1-i modulo n, composed with reversing all arrows.
    auto refl=[n](int v){return (1-v+n)%n;};
    vector<array<unsigned,12>> bits[2];
    vector<bool> seen(free.size(),false);
    for(int z=0;z<(int)free.size();z++)if(!seen[z]){
      auto [u,v]=free[z];int ru=refl(u),rv=refl(v),j=id[ru][rv];assert(j>=0);
      seen[z]=seen[j]=true;
      array<unsigned,12> A{},B{};
      A[u]|=1u<<v;B[v]|=1u<<u;
      if(j!=z){A[rv]|=1u<<ru;B[ru]|=1u<<rv;}
      else assert(ru==v&&rv==u);
      bits[0].push_back(A);bits[1].push_back(B);
    }
    int d=bits[0].size();assert(d==(n%2?(n+1)*(n-3)/4:n*(n-2)/4-1));
    vector<vector<uint64_t>> totals(omp_get_max_threads(),vector<uint64_t>(hist.size()));
    #pragma omp parallel for schedule(static)
    for(unsigned m=0;m<(1u<<d);m++){
      auto A=pinned;
      for(int j=0;j<d;j++){const auto& B=bits[m>>j&1][j];for(int v=0;v<n;v++)A[v]|=B[v];}
      int h=count_paths(n,A);assert(h>0&&h%2==1);totals[omp_get_thread_num()][h]++;
    }
    for(const auto& h:totals)for(size_t i=0;i<hist.size();i++)hist[i]+=h[i];
  }
  for(size_t k=1;k<hist.size();k+=2)if(hist[k])cout<<k<<" "<<hist[k]<<"\n";
}
