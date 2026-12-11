// Exact finite Smith census over Z/(2^R): unit pivots, then divide the even remainder.
// Input is a row-major square matrix in native-endian uint16_t.
// Output counts from valuation zero to R-1. Pivots are normalized modulo the current q.
#include <bits/stdc++.h>
using namespace std;
int main(int ac,char **av){
 if(ac!=3){cerr<<"usage: valuation_pivots DIM POWER_OF_TWO < row-major-uint16\n";return 2;}
 int n=stoi(av[1]),Q=stoi(av[2]);
 if(n<1||Q<2||Q>16384||(Q&(Q-1)))return 3;
 vector<uint16_t> buffer(size_t(n)*n);
 if(fread(buffer.data(),sizeof(uint16_t),buffer.size(),stdin)!=buffer.size())return 24;
 vector<uint16_t*> A(n);
 for(int i=0;i<n;i++)A[i]=buffer.data()+size_t(i)*n;
 int idx=0;
 for(int q=Q;q>=2;q/=2){
  int num=0;
  while(idx<n){
   int u=-1,v=-1;
   for(int i=idx;i<n && u<0;i++){
    const auto* row=A[i];
    for(int j=idx;j<n;j++)if(row[j]&1){u=i;v=j;break;}
   }
   if(u<0)break;
   swap(A[u],A[idx]);
   if(v!=idx)for(int i=idx;i<n;i++)swap(A[i][v],A[i][idx]);
   uint16_t* __restrict p=A[idx];int inv=1;
   while((inv*p[idx] & (q-1))!=1)inv+=2;
   vector<pair<int,int>> ranges;
   for(int j=idx+1;j<n;j+=64){
    const int end=min(n,j+64); bool active=false;
    for(int t=j;t<end;t++)if(p[t]){active=true;break;}
    if(active){
     if(!ranges.empty()&&ranges.back().second==j)ranges.back().second=end;
     else ranges.emplace_back(j,end);
    }
   }
   for(int i=idx+1;i<n;i++){
    uint16_t* __restrict row=A[i];int w=(inv*row[idx])&(q-1);
    if(!w)continue;
    for(auto [a,b]:ranges)
     for(int j=a;j<b;j++)row[j]=(row[j]-w*p[j])&(q-1);
    row[idx]=0;
   }
   idx++;num++;
  }
  if(q!=Q)cout<<',';
  cout<<num;
  for(int i=idx;i<n;i++)for(int j=idx;j<n;j++)A[i][j]>>=1;
 }
 cout<<'\n';
}
